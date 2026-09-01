# ClockWorld 0.4.0

- Replaces filename-driven model selection with an auditable bundled model
  registry containing model IDs, variants, coefficient SHA-256 values,
  provenance, claims scope, and registry evidence tiers.
- Adds registry support for frozen V6 Parent `core`, `ea_public`, and optional
  sensitivity variants. The release may also include formally gated V6 Lite
  `core`/`ea_public` K = 4 or 11 artifacts. Only artifacts in the signed
  highest-available freeze manifest appear in the registry; no placeholder
  coefficients are bundled, and a Parent-only degraded release is valid.
- Makes `generation = "production"` the scoring default. Selection is fixed
  before external validation by bundled input availability: V6 `ea_full`, then
  `ea_public`, then `core`; installations without any materialized V6 artifact
  fall back to V5 only for compatibility. Explicit archived V4/V5 calls remain
  available.
- Adds an explicit `training_median_fallback` policy. A fallback prediction is
  produced only when observed CpG fraction is at least 0.80 and observed
  absolute coefficient-weight coverage is at least 0.90. It is always labeled
  as evidence tier C and is never selected silently.
- Reports required, present, and missing CpGs plus both count and coefficient-
  weight coverage in structural and sample-level QC.
- Adds explicit EPICv2 base-CpG duplicate detection. The default is an error;
  median collapse requires opt-in and returns a collapse audit.

# ClockWorld 0.3.0

- Adds the frozen Clock.World V5 Parent model and V5 Lite candidates at K = 3,
  4, 5, 6, 8, 11, and 12.
- Makes V5 the default scoring generation while retaining archived V4 models
  through `generation = "v4"`.
- Adds model-generation fields to coverage and sample QC outputs.
- Preserves strict complete-probe scoring and explicit no-imputation failure
  states.
- Clarifies that sparse candidates have no bundled qMSP analytical or clinical
  validation.
