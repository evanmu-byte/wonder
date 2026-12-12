"""Read the primary IMOS archive in place, with no extraction of paths."""
import hashlib
import datetime as dt
import re
from pathlib import Path
from zipfile import ZipFile
import requests
import numpy as np

DATA = Path("data")
OUT = Path("results")
for folder in DATA, OUT:
    folder.mkdir(exist_ok=True)
ORIGIN = dt.datetime(2014, 3, 8)
HZ = 6000
PERTH = (3315, 3376)
URL = "https://imos-data.s3-ap-southeast-2.amazonaws.com/IMOS/ANMN/Acoustic/MH370.zip"
SHA = "00d0272042158cb8319fe5b3767abd0896ab36d8ff62e27917b2b678860f033a"


def fetch(url, file, sha):
    if not file.exists():
        temp = file.with_suffix(".partial")
        with requests.get(url, stream=True, timeout=180) as r, temp.open("wb") as f:
            r.raise_for_status()
            for block in r.iter_content(1024*512):
                f.write(block)
        temp.replace(file)
    with file.open('rb') as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != sha:
            raise ValueError(f"{file} SHA256 changed. Inspect before reuse.")


class Recordings:
    def __init__(self):
        file = DATA / "MH370.zip"
        fetch(URL, file, SHA)
        self.zip = ZipFile(file)
        self.position, self.calibration, self.sensitivity, self.times = {}, {}, {}, {}
        meta = self.zip.read("MH370/3315_3250_3376__MetaData.txt").decode()
        for block in meta.split("Curtin ID")[1:]:
            station = int(block.split()[0])
            coords = re.findall(r"(\d+) deg\s+([\d.]+)' ([SE])", block)
            self.position[station] = tuple((-1 if sign=="S" else 1)*(int(d)+float(m)/60)
                                           for d, m, sign in coords)
            self.calibration[station] = "MH370/Calibration/" + re.search(r"(\w{8}\.DAT)", block)[1]
            self.sensitivity[station] = float(re.search(r"sensitivity.*?(-[\d.]+)", block)[1])
            table = self.zip.read(f"MH370/IMOSFilesLocation{station}.txt").decode()
            files = {p.split("/")[-1]: p for p in self.zip.namelist()
                     if p.startswith(f"MH370/{station}_") and p.endswith(".DAT")}
            rows = []
            for line in table.splitlines():
                if ".DAT" in line:
                    name, day, time = line.split()
                    stamp = dt.datetime.fromisoformat(day+"T"+time)
                    rows.append(((stamp - ORIGIN).total_seconds(), files[name]))
            assert len(rows) == len(files) == len(set(rows))
            self.times[station] = sorted(rows)

    def read(self, name):
        raw = self.zip.read(name)
        assert b"Sample Rate 06000" in raw[:180]
        assert b"data is ok" in raw[-160:]
        body = raw.split(b"\n", 5)[5].rsplit(b"\nRecord Marker", 1)[0]
        assert len(body) % 2 == 0
        x = np.frombuffer(body, dtype=">u2").astype(float)
        return x - x.mean()


if __name__ == "__main__":
    a = Recordings()
    for i in a.position:
        print(i, a.position[i], a.calibration[i], a.sensitivity[i], len(a.times[i]))
        print(a.times[i][0], a.times[i][-1])
        for t, file in a.times[i][:6]:
            print(file, t, t+len(a.read(file))/HZ)
