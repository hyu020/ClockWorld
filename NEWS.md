# ClockWorld 0.6.0

- Provides only the latest frozen GC160 and GC12 models (167 distinct CpGs).
- Adds DeltaAge, ResidualEAA and optional cell-adjusted IEAA.
- Adds declared reference samples, grouped regressions and reusable EAA
  references for new batches and individual samples.
- Reports sample-level valid-CpG and absolute-weight coverage, with explicit
  frozen training-median imputation.
- Includes the 42-sample GSE141682 noob-beta example, CSV copies and independently
  calculated expected age and EAA values.
- Adds a complete worked vignette and Chinese user guide.

## Migration

Use model = "GC160", "GC12" or c("GC160", "GC12").
score_clockworld() is an alias for score_globalclock(). The old parent/lite,
k, generation and variant arguments are not mapped to new equations.
Use v0.4.0 or earlier tags to reproduce those historical models and APIs.
No other historical or candidate model resources are bundled in 0.6.0.
