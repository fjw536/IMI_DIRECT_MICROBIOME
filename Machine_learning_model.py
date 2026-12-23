"""IMI-DIRECT | Three-class prediction of adjudicated 48-month glycemic status.

Cohort: 637 participants, one row per participant in each of five baseline TSVs.
Classes: regression to NGR, persistent preD (IGR), incident T2D.
Design: 20 shared stratified 70:30 splits. For every split, tune the final
forest by mean macro one-vs-rest AUC over 10 stratified discovery folds.
Fit category encoders and both Boruta steps inside each training partition.
Refit on discovery, then evaluate the untouched test partition once.

Stage 1: Boruta on pooled species, subspecies and viral SGBs.
Stage 2: add richness and Shannon to the stage-1 shortlist and run Boruta
on each relevant combination of clinical, microbial and metabolite blocks.
"""

import argparse
import hashlib
import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from boruta import BorutaPy
import boruta.boruta_py as implementation
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, train_test_split
from sklearn.preprocessing import OneHotEncoder


class NumpyCompat:
    int, float, bool = int, float, bool

    def __getattr__(self, name):
        return getattr(np, name)


if version("Boruta") != "0.3":
    raise RuntimeError("Install Boruta==0.3 from the supplied requirements.")
implementation.np = NumpyCompat()


class TwoSidedBoruta(BorutaPy):
    def _do_tests(self, dec_reg, hit_reg, _iter):
        original = self.alpha
        try:
            self.alpha = original / 2
            result = super()._do_tests(dec_reg, hit_reg, _iter)
        finally:
            self.alpha = original
        self.confirmed = (result == 1).copy()
        return result


CLASSES = ["NGR", "preD", "T2D"]
PAIRS = [(0, 1), (1, 2), (0, 2)]
CONFIGS = {
    "clinical": ("clinical",),
    "microbial": ("microbial",),
    "metabolites": ("metabolites",),
    "clinical_micro": ("clinical", "microbial"),
    "clinical_metab": ("clinical", "metabolites"),
    "integrated": ("clinical", "microbial", "metabolites"),
}
# Edit these aliases or pass --columns mapping.json.
ALIASES = {
    "age": ["Age", "bsl_age"],
    "sex": ["Sex"],
    "bmi": ["BMI", "bsl_BMI"],
    "whr": ["Waist.Hip", "WHR", "Waist-to-hip ratio", "Waist-hip ratio"],
    "glucose": ["Fasting plasma glucose", "FPG", "Fasting glucose", "bsl_FPG"],
    "matsuda": ["Matsuda index", "Matsuda"],
    "hscrp": ["hsCRP", "High sensitivity C-reactive protein"],
    "smoking": ["Smoking", "Smoking status"],
    "activity": ["Physical activity", "Physical activity level", "PA"],
    "hdi": ["HDI", "Healthy Diet Indicator", "Healthy Diet Index"],
    "richness": ["Gene_richness", "bsl_gene_richness", "Genefam_richness",
                 "Gene family richness", "GeneFamilyRichness"],
    "shannon": ["Shannon", "Shannon index", "Shannon diversity index", "Shannon_diversity"],
}
DIVERSITY = ["richness", "shannon"]
FILES = {"metadata": "meta_637.txt", "metabolites": "metabolome_637.txt",
         "species": "mpa_clr_637.txt", "subspecies": "subspecies_637.txt",
         "viral": "vsc_637.txt"}
GRID = [(depth, leaf) for depth in (5, None) for leaf in (1, 5)]
TREES = 500
N_FOLDS = 10
N_REPEATS = 20
N_PARTICIPANTS = 637


def norm(label):
    return "".join(c for c in label.lower() if c.isalnum())


def load_data(folder, overrides):
    if set(overrides) - set(ALIASES):
        raise ValueError("Unknown mapping keys: " + str(set(overrides) - set(ALIASES)))
    frames = {}
    for block, filename in FILES.items():
        path = folder / filename
        with path.open(encoding="utf-8-sig") as f:
            cols = f.readline().rstrip("\r\n").split("\t")
        if len(set(cols)) != len(cols):
            raise ValueError(f"{filename}: duplicated headers")
        table = pd.read_csv(path, sep="\t", dtype=str, na_values=["na", ""])
        key = next((k for k in ("SampleID", "sample", "id", "ID", "sample_id",
                                "SubjectID", "Participant ID") if k in table), table.columns[0])
        table.index = table.pop(key).str.strip()
        if table.index.hasnans or not table.index.is_unique or (table.index == "").any():
            raise ValueError(f"{filename}: missing or duplicate IDs")
        if block != "metadata":
            bad = [c for c in table if norm(c) in {"glycatend", "t2d48m", "outcome",
                    "subjectid", "sampleid", "participantid", "timepoint", "id", "glycat48"}]
            if bad or table.empty:
                raise ValueError(f"{filename}: check predictor-only columns {bad}")
        frames[block] = table
    meta = frames.pop("metadata").sort_index()
    if len(meta) != N_PARTICIPANTS or "Gly_cat_end" not in meta:
        raise ValueError(f"Expected {N_PARTICIPANTS} rows with Gly_cat_end, found {len(meta)}.")
    if "SubjectID" in meta and (meta.SubjectID.isna().any() or meta.SubjectID.duplicated().any()):
        raise ValueError("Expected one row per participant.")
    labels = meta.Gly_cat_end.str.strip().str.lower().map(
        {"ngr": 0, "igr": 1, "pred": 1, "t2d": 2})
    if labels.isna().any() or labels.nunique() != 3:
        raise ValueError("Require NGR, preD (or IGR), T2D and no missing outcomes.")
    mapping = {}
    for feature, names in ALIASES.items():
        hits = ([overrides[feature]] if feature in overrides else
                [c for c in meta if norm(c) in {norm(x) for x in names}])
        if len(hits) != 1 or hits[0] not in meta:
            raise ValueError(f"Map {feature} explicitly with --columns. Headers: {list(meta)}")
        mapping[feature] = hits[0]
    if len(set(mapping.values())) != len(mapping) or "Gly_cat_end" in mapping.values():
        raise ValueError("Each predictor requires a distinct baseline column.")
    baseline = meta[list(mapping.values())].copy()
    baseline.columns = list(mapping)
    for name in baseline:
        baseline[name] = baseline[name].str.strip().replace("", np.nan)
        if name not in ("sex", "smoking", "activity"):
            baseline[name] = pd.to_numeric(baseline[name], errors="raise")
    if baseline.isna().any().any() or not np.isfinite(baseline.select_dtypes("number")).all().all():
        raise ValueError("Incomplete baseline risk factors or diversity indices.")
    blocks = {}
    for block, table in frames.items():
        if set(table.index) != set(meta.index):
            raise ValueError(f"Participant IDs in {block} do not match metadata.")
        d = table.loc[meta.index].apply(pd.to_numeric, errors="raise").add_prefix(block + "::")
        if not np.isfinite(d.to_numpy()).all():
            raise ValueError(f"Missing/nonfinite {block} values. Check the complete-case cohort.")
        blocks[block] = d
    return baseline, blocks, labels.to_numpy(dtype=int), mapping


def select(x, y, jobs):
    if not x.shape[1]:
        return []
    forest = RandomForestClassifier(max_depth=5, class_weight="balanced",
                                    random_state=1, n_jobs=jobs)
    selector = TwoSidedBoruta(forest, n_estimators="auto", perc=90, alpha=.05,
                              two_step=False, max_iter=100, random_state=1)
    selector.fit(x.to_numpy(dtype=float), y)
    return list(x.columns[selector.confirmed])


def transform(base, train, apply, categorical):
    clinical = base.drop(columns=DIVERSITY)
    continuous = clinical.drop(columns=categorical).apply(pd.to_numeric, errors="raise")
    enc = OneHotEncoder(handle_unknown="ignore", sparse_output=False, drop="if_binary")
    enc.fit(clinical.iloc[train][categorical])
    def encode(ix):
        cat = pd.DataFrame(enc.transform(clinical.iloc[ix][categorical]),
                           index=clinical.index[ix], columns=enc.get_feature_names_out())
        return pd.concat([continuous.iloc[ix], cat], axis=1).add_prefix("clinical::")
    return encode(train), encode(apply)


def feature_sets(base, blocks, y, train, apply, jobs, categorical):
    clinical_train, clinical_apply = transform(base, train, apply, categorical)
    taxa = pd.concat([blocks[k] for k in ["species", "subspecies", "viral"]], axis=1)
    chosen = select(taxa.iloc[train], y, jobs)
    micro = pd.concat([taxa[chosen], base[DIVERSITY].add_prefix("diversity::")], axis=1)
    layers = {"clinical": (clinical_train, clinical_apply),
              "microbial": (micro.iloc[train], micro.iloc[apply]),
              "metabolites": (blocks["metabolites"].iloc[train], blocks["metabolites"].iloc[apply])}
    yield "stage1", chosen, None, None
    for name, groups in CONFIGS.items():
        x, z = [pd.concat([layers[g][i] for g in groups], axis=1) for i in (0, 1)]
        keep = select(x, y, jobs)
        yield name, keep, x[keep], z[keep]


def model(params, seed, jobs):
    depth, leaf = params
    return RandomForestClassifier(n_estimators=TREES, max_depth=depth, min_samples_leaf=leaf,
                                  class_weight="balanced", random_state=seed, n_jobs=jobs)


def score(y, p):
    return roc_auc_score(y, p, multi_class="ovr", average="macro", labels=[0, 1, 2])


def evaluate(y, p):
    scores = {"macro_ovr": score(y, p)}
    for a, b in PAIRS:
        take = np.isin(y, [a, b])
        den = p[take, a] + p[take, b]
        prob = np.divide(p[take, b], den, out=np.full_like(den, .5), where=den > 0)
        scores[CLASSES[a] + "_vs_" + CLASSES[b]] = roc_auc_score(y[take] == b, prob)
    return scores


def importance(forest, x):
    import shap
    raw = shap.TreeExplainer(forest).shap_values(x)
    arr = np.stack(raw, axis=-1) if isinstance(raw, list) else np.asarray(raw)
    if arr.shape != (len(x), x.shape[1], 3):
        raise ValueError(f"Unexpected SHAP shape {arr.shape}")
    return np.abs(arr).mean(axis=0)


def save(rows, path):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)


def iteration(base, blocks, y, run, folder, jobs, categorical, use_shap):
    seed = 42 + run - 1
    train, test = train_test_split(np.arange(len(y)), test_size=.30,
                                   random_state=seed, stratify=y)
    if np.bincount(y[train], minlength=3).min() < N_FOLDS or len(set(y[test])) != 3:
        raise ValueError("Insufficient class counts for stratified evaluation.")
    cv = StratifiedKFold(n_splits=N_FOLDS, shuffle=True, random_state=seed)
    assignments = np.zeros(len(y), dtype=int)
    cv_rows, kept, metrics, predictions, shap_rows = [], [], [], [], []
    scores = {k: [] for k in CONFIGS}
    for fold, (tr, va) in enumerate(cv.split(train, y[train]), 1):
        a, b = train[tr], train[va]
        assert not np.intersect1d(a, b).size and not np.intersect1d(train, test).size
        assignments[b] = fold
        print(f"Run {run}, discovery fold {fold}", flush=True)
        for name, cols, x, v in feature_sets(base, blocks, y[a], a, b, jobs, categorical):
            kept.append(dict(fold=fold, configuration=name, count=len(cols), features=json.dumps(cols)))
            if name == "stage1":
                continue
            fold_scores = []
            for j, params in enumerate(GRID):
                # No predictors: a training-prior-only classifier ties all
                # validation predictions (AUC 0.5 for every candidate).
                if cols:
                    rf = model(params, seed * 100 + fold, jobs).fit(x, y[a])
                    val = score(y[b], rf.predict_proba(v))
                else:
                    val = .5
                fold_scores.append(val)
                cv_rows.append(dict(fold=fold, configuration=name, grid=j, n_features=len(cols),
                                    macro_ovr=val, prior_only=not bool(cols)))
            scores[name].append(fold_scores)
    assert np.all(assignments[train] > 0) and np.all(assignments[test] == 0)
    save(dict(id=base.index, label=np.array(CLASSES)[y], validation_fold=assignments,
              partition=np.where(assignments == 0, "test", "discovery")), folder / "split.tsv")
    save(cv_rows, folder / "cv.tsv")
    for name, cols, x, v in feature_sets(base, blocks, y[train], train, test, jobs, categorical):
        kept.append(dict(fold="refit", configuration=name, count=len(cols), features=json.dumps(cols)))
        if name == "stage1":
            continue
        means = np.mean(scores[name], axis=0)
        best = int(means.argmax())
        row = dict(iteration=run, seed=seed, configuration=name, grid=best, cv_auc=means[best],
                   depth=str(GRID[best][0]), min_leaf=GRID[best][1], n_features=len(cols),
                   n_train=len(train), n_test=len(test),
                   empty_folds=sum(r["prior_only"] for r in cv_rows
                                   if r["configuration"] == name and r["grid"] == best))
        if not cols:
            metrics.append(dict(**row, status="no_confirmed_features"))
            continue
        rf = model(GRID[best], seed, jobs).fit(x, y[train])
        p = rf.predict_proba(v)
        metrics.append(dict(**row, status="ok", **evaluate(y[test], p)))
        for i, idx in enumerate(test):
            predictions.append(dict(id=base.index[idx], configuration=name, truth=CLASSES[y[idx]],
                                    **dict(zip(CLASSES, p[i]))))
        if use_shap:
            for feature, values in zip(cols, importance(rf, v)):
                shap_rows.append(dict(iteration=run, configuration=name, feature=feature,
                                      MeanAbsSHAP=values.mean(), **dict(zip(CLASSES, values))))
    save(kept, folder / "features.tsv")
    save(predictions, folder / "predictions.tsv")
    if shap_rows:
        save(shap_rows, folder / "shap.tsv")
    save(metrics, folder / "scores.tsv")
    return metrics, shap_rows


def summarize(metrics, shaps, root):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    data = pd.DataFrame(metrics)
    save(data, root / "performance.tsv")
    ok = data[data.status == "ok"]
    if ok.empty:
        raise RuntimeError("No models could be fitted. See performance.tsv.")
    cols = ["macro_ovr"] + [CLASSES[a] + "_vs_" + CLASSES[b] for a, b in PAIRS]
    summary = ok.groupby("configuration")[cols].agg(["count", "mean", "std"])
    summary.columns = ["_".join(x) for x in summary.columns]
    summary.reindex(list(CONFIGS)).to_csv(root / "summary.tsv", sep="\t")
    rng = np.random.default_rng(20)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
    for ax, key in zip(axes.flat, cols):
        for i, name in enumerate(CONFIGS, 1):
            values = ok.loc[ok.configuration == name, key].values
            if len(values):
                ax.boxplot(values, positions=[i], vert=False, widths=.5, showfliers=False,
                           medianprops={"color": "#B54832"}, manage_ticks=False)
                ax.scatter(values, i + rng.uniform(-.15, .15, len(values)), alpha=.55,
                           color="#16609a", s=13)
        ax.set_yticks(range(1, 7), list(CONFIGS))
        ax.set_ylim(6.7, .3)
        ax.set_xlim(0, 1.02)
        ax.axvline(.5, color="grey", ls="--", lw=.8)
        ax.set_title(key.replace("_", " "))
        ax.set_xlabel("Held-out AUC")
    fig.tight_layout()
    fig.savefig(root / "AUC_boxplots.pdf")
    plt.close(fig)
    counts = ok.groupby("configuration").size()
    if shaps:
        tab = pd.DataFrame(shaps)
        for name, group in tab.groupby("configuration"):
            means = group.groupby("feature")[["MeanAbsSHAP"] + CLASSES].sum() / counts[name]
            means["n_selected"] = group.groupby("feature").size()
            means["n_fitted"] = counts[name]
            means["selection_frequency"] = means.n_selected / counts[name]
            means = means.sort_values("MeanAbsSHAP", ascending=False)
            means.to_csv(root / f"SHAP_{name}.tsv", sep="\t")
            top = means.head(30).iloc[::-1]
            fig, ax = plt.subplots(figsize=(11, max(3, .29 * len(top) + 1.3)))
            ax.barh(top.index, top.MeanAbsSHAP, color="#16609a")
            ax.set_xlabel("Mean absolute held-out SHAP value across classes and fitted splits")
            ax.set_title(name)
            fig.savefig(root / f"Top30_SHAP_{name}.pdf", bbox_inches="tight")
            plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=Path("Outputs"))
    parser.add_argument("--out", type=Path, default=Path("Outputs/ML_three_class"))
    parser.add_argument("--columns", type=Path, help="JSON mapping of predictor keys to metadata headers")
    parser.add_argument("--jobs", type=int, default=-1)
    parser.add_argument("--numeric", nargs="*", choices=["smoking", "activity"], default=[])
    parser.add_argument("--no-shap", action="store_true")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    overrides = json.loads(args.columns.read_text()) if args.columns else {}
    base, blocks, y, mapping = load_data(args.input, overrides)
    categorical = [f for f in ["sex", "smoking", "activity"] if f not in args.numeric]
    for c in args.numeric:
        if not np.isfinite(pd.to_numeric(base[c], errors="raise")).all():
            raise ValueError("Invalid values in " + c)
    if min(np.bincount(y)) * .7 < N_FOLDS:
        raise ValueError("Too few participants in a class for discovery CV.")
    print("Class counts:", dict(zip(CLASSES, np.bincount(y).tolist())))
    print("Metadata mapping:", mapping, "Categorical:", categorical)
    print("Block sizes:", {k: v.shape[1] for k, v in blocks.items()})
    if args.check_only:
        return
    if not args.no_shap:
        import shap
    def digest(path):
        h = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1048576), b""):
                h.update(chunk)
        return h.hexdigest()
    root = args.out
    root.mkdir(parents=True, exist_ok=True)
    manifest = dict(mapping=mapping, categorical=categorical, classes=CLASSES, grid=GRID,
                    configurations=CONFIGS, iterations=N_REPEATS, folds=N_FOLDS, trees=TREES,
                    shap=not args.no_shap, jobs=args.jobs, script=digest(Path(__file__)),
                    inputs={fn: digest(args.input / fn) for fn in FILES.values()},
                    versions={p: version(p) for p in ["numpy", "scipy", "pandas", "scikit-learn",
                              "Boruta", "matplotlib"] + ([] if args.no_shap else ["shap"])})
    settings = json.dumps(manifest, indent=2, sort_keys=True)
    log = root / "settings.json"
    if any(root.iterdir()) and not (args.resume and log.exists() and log.read_text() == settings):
        raise ValueError("Choose an empty --out directory or --resume an unchanged run.")
    log.write_text(settings)
    metrics, shaps = [], []
    for run in range(1, N_REPEATS + 1):
        folder = root / f"run_{run:02d}"
        folder.mkdir(exist_ok=True)
        done = folder / "complete.json"
        if done.is_file():
            saved = json.loads(done.read_text())
            rows, impacts = saved["scores"], saved["shap"]
        else:
            rows, impacts = iteration(base, blocks, y, run, folder, args.jobs,
                                      categorical, not args.no_shap)
            tmp = done.with_suffix(".tmp")
            tmp.write_text(json.dumps(dict(scores=rows, shap=impacts), default=float))
            tmp.replace(done)
        metrics.extend(rows)
        shaps.extend(impacts)
    summarize(metrics, shaps, root)
    print("Completed. Review performance.tsv for empty folds or failed configurations.")


if __name__ == "__main__":
    main()
