"""Verify retained archives and extract repeat 2 for the frozen anchors."""
import json
from pathlib import Path
import subprocess

from src.inspect_data import digest

target = Path("data/raw/ipd51")
target.mkdir(exist_ok=False)
inventory = {}
members = [f"ST_{index}_2.dat" for index in (5,20,95)]
for number in range(11,21):
    network = f"R{number}"
    manifest = json.loads(Path(f"evidence/sources/{network}-archive.json").read_text())
    archive = Path(manifest["local"])
    assert digest(archive) == manifest["sha256"]
    destination = target / network
    subprocess.run(["7zz","x",str(archive),f"-o{destination}",
                    *(f"-ir!{name}" for name in members)],check=True,capture_output=True)
    records = {name: list(destination.rglob(name)) for name in members}
    assert all(len(paths)==1 for paths in records.values())
    inventory[network] = {"archive_sha256":manifest["sha256"],
                          "members":{name:digest(paths[0]) for name,paths in records.items()}}
    print(network,flush=True)
(target/"inventory.json").write_text(json.dumps(inventory,indent=2)+"\n")
