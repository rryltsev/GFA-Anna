"""Keep the r10 trajectory identities and MTK protocol, restrict local starts to r11."""
import csv
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
ROUTE = HERE/"r11"
SCHEDULE = "75ca5fe127b873fb026462d55ea6cc6c32d86223e8b7d433cd2f90aa7d5a8ce4"
PARENT = "840f6348bb048f559a7d7b4f071e964553021be7ddf4d209c599c278a2606e75"


def require(ok,detail):
    if not ok:
        raise ValueError(detail)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def selected():
    manifest = (ROUTE/"manifest.json").read_bytes()
    require(sha256(manifest).hexdigest()==SCHEDULE,"schedule hash")
    info = json.loads(manifest)
    require(info["revision"]=="r11" and info["parent_input_hash"]==PARENT
            and info["execution"]=="local only" and info["list_approved"] is True
            and info["launch_allowed"] is True,"r11 approval")
    for k,h in info["outputs_sha256"].items():
        require(sha256((ROUTE/k).read_bytes()).hexdigest()==h,k)
    require((ROUTE/"protocol.json").read_bytes()==(HERE/"r10/protocol.json").read_bytes(),
            "changing protocol requires a new series")
    jobs = read(ROUTE/"queue.csv")
    controls = read(ROUTE/"completed_controls.csv")
    states = read(ROUTE/"states.csv")
    old = read(HERE/"r10/queue.csv")
    eligible = {s["id"] for s in states}
    require(jobs==[j for j in old if j["id"] in eligible] and len(eligible)==41
            and len(jobs)==123 and controls==old[5:8] and all(j["id"] not in eligible for j in controls),
            "unexpected local jobs")
    return states,jobs,controls


if __name__=="__main__":
    rows,queue,archive = selected()
    print("Active states",len(rows),"jobs",len(queue),"diagnostic only",len(archive))
