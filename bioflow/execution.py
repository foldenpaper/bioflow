"""Select planned blocks and keep only objects that later blocks can use."""
from __future__ import annotations


def execution_blocks(blocks, only):
    return [block for block in blocks if not only or block["id"] in only
            or block.get("source_dataset") in only]


def manifest(blocks, joint):
    """The requested steps. steps.jsonl separately records actual calls and effective parameters."""
    selected = [*blocks, joint] if joint else blocks
    return [{"dataset": d.get("id", "joint"), "recipe": d.get("recipe", "joint"),
             "steps": [{"step": st["step"], "card": st.get("card"),
                        "params": (d.get("params") or {}).get(st["step"], {})}
                       for st in d.get("steps") or []]} for d in selected]


def release_completed(ctx, remaining, *, joint):
    parents = {d.get("source_dataset") for d in remaining}
    prefixes = ctx.get("contrast_prefixes", {})
    for key in list(prefixes):
        if key[0] not in parents:
            del prefixes[key]
    if joint:
        return
    refs = set()
    for block in remaining:
        params = block.get("params") or {}
        refs.add((params.get("deconvolution") or {}).get("reference"))
        refs.add(params.get("signature_from"))
    for group in ("adata", "de", "contrast"):
        objects = ctx.get(group, {})
        for key in list(objects):
            if key not in refs and key not in parents:
                del objects[key]
