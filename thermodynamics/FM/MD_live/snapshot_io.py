"""Read frozen, hashed plan inputs. Never write to historical snapshots or start jobs."""
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LIVE = "FM/MD_live/"


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def table(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def keyed(data, n, key="id"):
    items = {r[key]:r for r in data}
    require(len(items)==len(data)==n and "" not in items, (key, n, len(items)))
    return items


class Snapshot:
    def __init__(self, revision, parent, commit, sha_chapter, sha_parent, other=None):
        self.revision, self.parent, self.commit = revision, parent, commit
        self.out = HERE / revision
        self.old = LIVE + parent + "/"
        self.pins = dict(other or {})
        self.inputs, self.files = {}, {}
        self.pins[self.old+"manifest.json"] = sha_parent
        self.pins["chapter1/SHA256SUMS.txt"] = sha_chapter
        self.prior = json.loads(self.read(self.old+"manifest.json"))
        require(self.prior["revision"] == parent, parent)
        for name, digest in self.prior["outputs_sha256"].items():
            self.pins[self.old+name] = digest
        for line in self.read("chapter1/SHA256SUMS.txt").decode("utf-8-sig").splitlines():
            digest, name = line.split("  ",1)
            self.pins["chapter1/"+name] = digest

    def read(self, name):
        path = (ROOT / name).resolve()
        require(name in self.pins and path.is_relative_to(ROOT), name)
        data = path.read_bytes() if path.is_file() else None
        if data is None or sha(data) != self.pins[name]:
            data = subprocess.check_output(["git", "-C", str(ROOT.parent), "cat-file", "blob",
                                            self.commit+":thermodynamics/"+name])
        self.inputs[name] = sha(data)
        require(self.inputs[name] == self.pins[name], name)
        return data

    def rows(self, name):
        return table(self.read(name))

    def save(self, name, data):
        buf = io.StringIO()
        writer = csv.DictWriter(buf, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
        self.files[name] = buf.getvalue().encode("utf-8-sig")

    def finish(self, create, summary, computed=()):
        for name in self.files:
            require(Path(name).name == name, name)
        manifest = dict(revision=self.revision, parent=self.parent, audit_commit=self.commit,
                        audit_complete=False, list_approved=False, launch_allowed=False,
                        inputs_sha256=self.inputs, outputs_sha256={k:sha(v) for k,v in self.files.items()}, **summary)
        self.files["manifest.json"] = (json.dumps(manifest, indent=2, sort_keys=True)+"\n").encode()
        if create:
            self.out.mkdir(exist_ok=True)
            require({p.name for p in self.out.iterdir()} == set(computed), "unexpected files in "+self.revision)
            for name, data in self.files.items():
                if name not in computed:
                    with (self.out/name).open("xb") as fp:
                        fp.write(data)
        for name, data in self.files.items():
            require((self.out/name).read_bytes()==data, name)
