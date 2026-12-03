# Retired lessons

Lessons that were superseded or pruned from `LESSONS.md` are archived here for auditability.

- [2026-12-03 · agent] Prefer running BioFlow analyses and figure redraws on a Colab v5e1 TPU rather than locally on the Mac; check `colab sessions` first to reuse an existing live session, and never auto-stop or release a named Colab runtime after runs or failures (without using fake idle-timeout bypass loops). Why: User explicitly requested avoiding local runs in favor of requesting/reusing a persistent v5e1 TPU runtime until they choose to release it. Applies to: AGENTS.md, skills/colab.md, all BioFlow runs. Source: skills/colab.md:10-15. Verified: 2026-12-03. *(Superseded: 2026-12-03 by Tier-1 local / Tier-2 Colab routing in `AGENTS.md`)*
