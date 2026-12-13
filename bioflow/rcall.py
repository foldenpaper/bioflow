"""Call a card's official R package from its run.py.

A card whose numbers come from an R package keeps a Python run.py (input checks, AnnData in and out,
tables and plot data) and puts the R side in methods/<id>/official.R, which defines

    main(inp, params)   # inp: named list of the inputs; params: named list from JSON

and returns list(tables = list(<name> = data.frame, ...), values = list(...)).

Inputs are passed by name: `matrix(X, rows, cols)` becomes a dgCMatrix (or a dense matrix with
dense=True) with dimnames, a pandas DataFrame becomes a data.frame (row names kept), anything else
goes through JSON. Tables come back as DataFrames indexed by their R row names.
"""
from __future__ import annotations

import json
import subprocess
import tempfile
import uuid
from pathlib import Path

DRIVER = r"""
suppressPackageStartupMessages({ library(Matrix); library(jsonlite) })
args <- commandArgs(trailingOnly = TRUE)
work <- args[[1]]; card_r <- args[[2]]
man <- fromJSON(file.path(work, "inputs.json"), simplifyVector = FALSE)
inp <- list()
for (nm in names(man)) {
  m <- man[[nm]]
  if (m$type == "matrix") {
    X <- as(readMM(file.path(work, m$file)), "CsparseMatrix")
    dimnames(X) <- list(readLines(file.path(work, m$rows)), readLines(file.path(work, m$cols)))
    if (isTRUE(m$dense)) X <- as.matrix(X)
    inp[[nm]] <- X
  } else if (m$type == "frame") {
    classes <- rep(NA_character_, m$width)
    classes[unlist(m$text)] <- "character"
    if (length(m$logical)) classes[unlist(m$logical)] <- "logical"
    inp[[nm]] <- read.csv(file.path(work, m$file), row.names = 1, check.names = FALSE,
                          colClasses = classes, na.strings = m$missing, stringsAsFactors = FALSE)
  } else {
    inp[[nm]] <- fromJSON(file.path(work, m$file), simplifyVector = TRUE)
  }
}
params <- fromJSON(file.path(work, "params.json"), simplifyVector = TRUE)
if (length(params) == 0) params <- list()
if (is.null(params$n_cpus)) params$n_cpus <- 1L
# BiocParallel back end for params$n_cpus workers: forked workers on Linux/macOS, serial on Windows or 1 core
bioflow_bpparam <- function(n = params$n_cpus) {
  n <- as.integer(n)
  if (is.na(n) || n <= 1L || .Platform$OS.type == "windows") return(BiocParallel::SerialParam())
  BiocParallel::MulticoreParam(workers = n)
}
.bioflow_called <- character(0)  # official functions that ran (bioflow verify-official asks for them)
if (file.exists(file.path(work, "trace.txt"))) {
  for (nm in readLines(file.path(work, "trace.txt"))) {
    pf <- strsplit(nm, "::", fixed = TRUE)[[1]]
    if (length(pf) == 2 && requireNamespace(pf[1], quietly = TRUE))
      try(suppressMessages(trace(pf[2], where = asNamespace(pf[1]), print = FALSE,
            tracer = bquote(.bioflow_called <<- c(.bioflow_called, .(nm))))), silent = TRUE)
  }
}
env <- new.env()
sys.source(card_r, envir = env)
res <- env$main(inp, params)
dir.create(file.path(work, "out"), showWarnings = FALSE)
missing <- readLines(file.path(work, "missing.txt"), warn = FALSE)
schema <- list()
for (nm in names(res$tables)) {
  tab <- as.data.frame(res$tables[[nm]], optional = TRUE)
  text <- vapply(tab, function(x) is.character(x) || is.factor(x), logical(1))
  schema[[nm]] <- as.list(unname(c(0L, which(text))))
  write.csv(tab, file.path(work, "out", paste0(nm, ".csv")), na = missing)
}
write_json(schema, file.path(work, "out", "schema.json"), auto_unbox = TRUE)
pk <- if (is.null(res$packages)) character(0) else res$packages
vers <- sapply(pk, function(p) as.character(packageVersion(p)))
tp <- unique(sub("::.*", "", unique(.bioflow_called)))
vers <- c(vers, sapply(setdiff(tp, names(vers)), function(p) as.character(packageVersion(p))))
writeLines(toJSON(list(values = res$values, versions = as.list(vers), called = unique(.bioflow_called),
                       R = paste0(R.version$major, ".", R.version$minor)),
                  auto_unbox = TRUE, digits = NA, null = "null", na = "null"),
           file.path(work, "out", "values.json"))
"""


class RPackageMissing(RuntimeError):
    """Rscript or one of the card's R packages is not installed."""


def matrix(X, rows, cols, dense: bool = False):
    """Mark a matrix input (rows x cols) for call()."""
    return {"_matrix": X, "rows": [str(r) for r in rows], "cols": [str(c) for c in cols], "dense": dense}


_FOUND: set[str] = set()


def missing(packages) -> list[str]:
    """R packages (plus Matrix, jsonlite) that are not installed; ['Rscript'] when R itself is missing.
    Looks the packages up without loading them (NetBID2 alone takes ~15 s to load) and remembers the ones found."""
    from .methods import rscript_bin
    exe = rscript_bin()
    if not exe:
        return ["Rscript"]
    pkgs = [p for p in ["Matrix", "jsonlite", *packages] if p not in _FOUND]
    if not pkgs:
        return []
    expr = "cat(Filter(function(p) !nzchar(system.file(package=p)), c(%s)), sep='\\n')" % \
        ",".join(f"'{p}'" for p in pkgs)
    r = subprocess.run([exe, "--vanilla", "-e", expr], capture_output=True, text=True, timeout=300)
    miss = [x for x in r.stdout.split() if x]
    _FOUND.update(p for p in pkgs if p not in miss)
    return miss


def require(card: dict) -> None:
    """Raise RPackageMissing with an install hint when the card's R packages are not there."""
    pk = (card.get("requires") or {}).get("r_packages") or []
    miss = missing(pk)
    if miss:
        hint = (card.get("requires") or {}).get("r_install") or "see skills/colab_reference.md (R packages)"
        raise RPackageMissing(f"{card['id']} needs R packages {', '.join(miss)} ({hint})")


def call(card: dict, inputs: dict, params: dict | None = None, r_file: str = "official.R",
         timeout: int = 0) -> dict:
    """Run methods/<id>/<r_file>::main(inp, params). Returns {'tables': {name: DataFrame},
    'values': dict, 'versions': {package: version}, 'R': version}."""
    require(card)
    return run_script(card["_dir"] / r_file, inputs, params, tag=card["id"], timeout=timeout)


def run_script(r_path, inputs: dict, params: dict | None = None, *, packages=(), tag: str = "r",
               timeout: int = 0) -> dict:
    """Same as call() for an R file outside a card (e.g. bioflow/r/limma_de.R)."""
    import numpy as np
    import pandas as pd

    from .methods import rscript_bin
    if packages:
        miss = missing(packages)
        if miss:
            raise RPackageMissing(f"{tag} needs R packages {', '.join(miss)}")
    with tempfile.TemporaryDirectory(prefix=f"bioflow_rcall_{tag}_") as tmp:
        w = Path(tmp)
        man = {}
        missing_value = uuid.uuid4().hex
        (w / "missing.txt").write_text(missing_value, encoding="ascii")
        for i, (name, val) in enumerate(inputs.items()):
            if isinstance(val, dict) and "_matrix" in val:
                import scipy.io
                import scipy.sparse as sp
                X = val["_matrix"]
                X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X, dtype=float))
                scipy.io.mmwrite(str(w / f"in{i}.mtx"), X.astype(float))
                (w / f"in{i}_rows.txt").write_text("\n".join(val["rows"]) + "\n", encoding="utf-8")
                (w / f"in{i}_cols.txt").write_text("\n".join(val["cols"]) + "\n", encoding="utf-8")
                man[name] = {"type": "matrix", "file": f"in{i}.mtx", "rows": f"in{i}_rows.txt",
                             "cols": f"in{i}_cols.txt", "dense": bool(val["dense"])}
            elif isinstance(val, pd.DataFrame):
                if val.index.nlevels != 1 or not val.index.is_unique or val.index.hasnans:
                    raise ValueError(f"{name}: R data.frame needs unique, non-missing row names")
                logical = [j for j, dtype in enumerate(val.dtypes, 2)
                           if pd.api.types.is_bool_dtype(dtype)]
                text = [1] + [j for j, dtype in enumerate(val.dtypes, 2)
                              if not pd.api.types.is_numeric_dtype(dtype) and not pd.api.types.is_bool_dtype(dtype)]
                out_df = val
                if logical:
                    out_df = val.copy()
                    for col in [val.columns[j - 2] for j in logical]:
                        out_df[col] = out_df[col].map({True: "TRUE", False: "FALSE"})
                out_df.to_csv(w / f"in{i}.csv", na_rep=missing_value)
                man[name] = {"type": "frame", "file": f"in{i}.csv", "width": len(val.columns) + 1,
                             "text": text, "logical": logical, "missing": missing_value}
            else:
                (w / f"in{i}.json").write_text(json.dumps(val), encoding="utf-8")
                man[name] = {"type": "json", "file": f"in{i}.json"}
        (w / "inputs.json").write_text(json.dumps(man), encoding="utf-8")
        (w / "params.json").write_text(json.dumps(params or {}, default=str), encoding="utf-8")
        from .verify_official import r_trace_names
        trace = r_trace_names()
        if trace:
            (w / "trace.txt").write_text("\n".join(trace) + "\n", encoding="utf-8")
        (w / "driver.R").write_text(DRIVER, encoding="utf-8")
        r = subprocess.run([rscript_bin(), "--vanilla", str(w / "driver.R"), str(w),
                            str(r_path)],
                           capture_output=True, text=True, timeout=timeout or None)
        if r.returncode != 0:
            raise RuntimeError(f"{tag} R failed:\n{(r.stderr or r.stdout)[-3000:]}")
        out = w / "out"
        schema = json.loads((out / "schema.json").read_text(encoding="utf-8"))
        tables = {}
        for f in sorted(out.glob("*.csv")):
            types = {index: str for index in schema[f.stem]}
            table = pd.read_csv(f, dtype=types, keep_default_na=False, na_values=[missing_value])
            index = table.pop(table.columns[0])
            table.index = pd.Index(index.to_numpy(), name=None)
            tables[f.stem] = table
        meta = json.loads((out / "values.json").read_text(encoding="utf-8"))
        if isinstance(meta.get("called"), str):  # toJSON(auto_unbox) turns a single traced call into a string
            meta["called"] = [meta["called"]]
        if trace:
            from .verify_official import r_trace_record
            r_trace_record(meta.get("called") or [], meta.get("versions") or {})
    return {"tables": tables, "values": meta.get("values") or {}, "versions": meta.get("versions") or {},
            "R": meta.get("R"), "called": meta.get("called") or []}
