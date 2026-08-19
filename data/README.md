# Data

Large downloaded datasets are ignored by Git.

The full workflow downloads public Therapeutics Data Commons datasets into:

- `data/BBB/`
- `data/CYP/`
- `data/DILI/`
- `data/hERG/`
- `data/solubility/`

Use:

```bash
bash workflows/run_pipeline.sh
```

For a tiny local smoke test:

```bash
bash workflows/run_demo_smoke_test.sh
```
