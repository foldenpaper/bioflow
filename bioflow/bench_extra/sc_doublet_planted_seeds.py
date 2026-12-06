"""Doublet detection must hold for every random set of planted doublets, not one lucky draw."""
from bioflow.bench_cases import _doublet_metrics, _run, _with_doublets, case


@case("sc_doublet_planted_seeds", packages=("scanpy", "skimage"))
def sc_doublet_planted_seeds(params, workdir, cache):
    """8 % planted heterotypic doublets drawn three times (seeds 21, 3, 7): report the worst draw."""
    runs = []
    for seed in (21, 3, 7):
        a = _with_doublets(workdir, cache, 0.08, seed=seed)
        a = _run("doublet_scrublet", a, workdir, **{**params, "remove": False})
        runs.append(_doublet_metrics(a))
    return {"worst_auroc": min(r["auroc"] for r in runs), "worst_recall": min(r["recall"] for r in runs),
            "worst_singlets_flagged": max(r["singlets_flagged"] for r in runs),
            "mean_recall": sum(r["recall"] for r in runs) / len(runs)}
