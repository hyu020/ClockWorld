"""Compare R example results with independent NumPy equations and frozen source."""
import csv, json, pathlib, sys
import numpy as np
root = pathlib.Path(sys.argv[1])
source = pathlib.Path(sys.argv[2])/"M09/V1005.3/models"
out = pathlib.Path(sys.argv[3]); out.mkdir(parents=True,exist_ok=True)
def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))
beta_rows = rows(root/"inst/extdata/example_beta.csv")
sample_ids = list(beta_rows[0])[1:]
beta = {r["cpg"]:r for r in beta_rows}
metadata = {r["sample_id"]:r for r in rows(root/"inst/extdata/example_metadata.csv")}
age = np.array([float(metadata[s]["chronAge"]) for s in sample_ids])
expected = rows(root/"inst/extdata/example_expected.csv")
records=[]
for model in ("GC160","GC12"):
    w=rows(source/f"{model}_coefficients.csv")
    cpg_key=list(w[0])[0]
    coefficients=np.array([float(r["coefficient"]) for r in w])
    bundled=rows(root/f"inst/extdata/{model}_coefficients.csv")
    assert [r["cpg"] for r in bundled]==[r[cpg_key] for r in w]
    assert np.array_equal(coefficients,np.array([float(r["coefficient"]) for r in bundled]))
    assert np.array_equal(np.array([float(r["training_median"]) for r in w]),
                          np.array([float(r["training_median"]) for r in bundled]))
    matrix=np.array([[float(beta[r[cpg_key]][s]) for r in w] for s in sample_ids])
    j=json.loads((source/f"{model}_original.json").read_text(encoding="utf-8-sig"))
    intercept=j["intercept"] if model=="GC160" else j["model"]["intercept"]
    if model=="GC12":
        assert [r[cpg_key] for r in w]==j["features"]
        np.testing.assert_allclose(coefficients,j["model"]["coefficients"],atol=1e-12,rtol=0)
    prediction=intercept+matrix@coefficients
    design=np.column_stack((np.ones(len(age)),age))
    residual=prediction-design@np.linalg.lstsq(design,prediction,rcond=None)[0]
    got={r["sample_id"]:r for r in expected if r["model"]==model}
    for measure,values in (("DNAmAge",prediction),("DeltaAge",prediction-age),("ResidualEAA",residual)):
        error=float(np.max(np.abs(values-np.array([float(got[s][measure]) for s in sample_ids]))))
        assert error < 1e-8, (model,measure,error)
        records.append({"model":model,"measure":measure,"max_absolute_difference":error,
                        "tolerance":1e-8,"reference":"frozen source; independent NumPy"})
with (out/"independent_python_equivalence.csv").open("w",newline="",encoding="utf-8") as f:
    writer=csv.DictWriter(f,fieldnames=list(records[0]))
    writer.writeheader();writer.writerows(records)
print(json.dumps({"checks":len(records),"max_absolute_difference":max(r["max_absolute_difference"] for r in records),
                  "samples":len(sample_ids),"CpGs":len(beta),"numpy":np.__version__}))
