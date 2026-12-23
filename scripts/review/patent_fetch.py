# This file is part of chemsuite.
# Copyright (C) 2026 Hunter Picard
#
# chemsuite is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# chemsuite is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with chemsuite.  If not, see <https://www.gnu.org/licenses/>.
"""What the USPTO's weekly grant files hold for chemistry, without storing the week.

A week of the Grant Red Book (product ``PTGRDT``) is one tar of 3-5 GB with a zip per patent: its
XML, page pictures (TIFF) and, for drawn structures, ChemDraw (CDX) and MOL files. ``scan`` makes
one ordinary download and filters it as it streams: it counts the files of every patent, and keeps
the zips of medicinal chemistry patents (classed in both A61P and C07D) up to a size cap. The
server refuses many small parallel reads, so there is one connection only. The API key is read from
``~/.config/chemsuite/uspto_key`` and is sent to ``api.uspto.gov`` alone, never to the host it
redirects to.

Everything lives under ``samples/ocsr/patents/`` (local data, not committed). It runs in any
interpreter that has ``certifi``::

    python scripts/review/patent_fetch.py scan 2026 I20261208
    python scripts/review/patent_fetch.py report I20261208
"""

from __future__ import annotations

import argparse
import http.client
import io
import json
import re
import ssl
import tarfile
import time
import zipfile
from collections import Counter
from pathlib import Path
from urllib.parse import urlsplit

import certifi

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "samples" / "ocsr" / "patents"
KEY = Path.home() / ".config" / "chemsuite" / "uspto_key"
API = "api.uspto.gov"
FILES = "/api/v1/datasets/products/files/PTGRDT"
CONTEXT = ssl.create_default_context(cafile=certifi.where())
#: what is kept: patents with this many drawn structures, until the cap is reached
STRUCTURES = (20, 600)
KEPT_BYTES = 1_500_000_000
KIND = re.compile(r"-([A-Z])\d+\.([A-Z]+)$")


def signed_link(year: str, week: str) -> str:
    connection = http.client.HTTPSConnection(API, timeout=40, context=CONTEXT)
    headers = {"X-API-KEY": KEY.read_text().strip()}
    connection.request("GET", f"{FILES}/{year}/{week}.tar", headers=headers)
    reply = connection.getresponse()
    link = reply.getheader("Location")
    connection.close()
    if reply.status != 302 or not link:
        raise SystemExit(f"{API} answered {reply.status}")
    return link


class Download(io.RawIOBase):
    """The tar as one forward stream, taken up again where it stopped if the connection drops."""

    def __init__(self, link: str) -> None:
        parts = urlsplit(link)
        self.host, self.path = parts.netloc, f"{parts.path}?{parts.query}"
        self.at = self.size = self.drops = 0
        self.open()

    def open(self) -> None:
        self.connection = http.client.HTTPSConnection(self.host, timeout=60, context=CONTEXT)
        self.connection.request("GET", self.path, headers={"Range": f"bytes={self.at}-"})
        self.reply = self.connection.getresponse()
        if self.reply.status != 206:
            raise SystemExit(f"{self.host} answered {self.reply.status} at {self.at}")
        self.size = int(self.reply.getheader("Content-Range").rpartition("/")[2])

    def readable(self) -> bool:
        return True

    def readinto(self, buffer) -> int:
        while self.at < self.size:
            try:
                count = self.reply.readinto(buffer)
            except (http.client.HTTPException, OSError):
                count = 0
            if count:
                self.at += count
                return count
            self.drops += 1
            if self.drops > 5:
                raise SystemExit(f"the download stopped {self.drops} times, last at {self.at}")
            self.connection.close()
            time.sleep(5)
            self.open()
        return 0


def describe(data: bytes) -> dict:
    """The files of one patent's zip by kind, and whether it is a medicinal chemistry patent."""
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        kinds: Counter[str] = Counter()
        xml = ""
        for item in archive.infolist():
            name = item.filename.upper()
            drawn = KIND.search(name)
            kinds[".".join(drawn.groups()) if drawn else name.rpartition(".")[2]] += 1
            if name.endswith(".XML") and not xml:
                xml = archive.read(item).decode("utf8", "replace")
    classes = {
        "".join(found)
        for found in re.findall(
            r"<section>(\w)</section>\s*<class>(\d+)</class>\s*<subclass>(\w)</subclass>", xml
        )
    }
    title = re.search(r"<invention-title[^>]*>(.*?)</invention-title>", xml, re.S)
    plain = re.sub(r"<[^>]+>", "", title.group(1)) if title else ""
    return {"kinds": dict(kinds), "classes": sorted(classes), "title": plain[:120]}


def scan(year: str, week: str) -> None:
    folder = DATA / week
    folder.mkdir(parents=True, exist_ok=True)
    source = Download(signed_link(year, week))
    start = time.perf_counter()
    rows, kept, told = [], 0, 0
    with tarfile.open(fileobj=io.BufferedReader(source, 1 << 20), mode="r|") as week_tar:
        for member in week_tar:
            name = Path(member.name).name
            if not name.upper().endswith(".ZIP") or name.upper().startswith("DTDS"):
                continue
            data = week_tar.extractfile(member).read()
            row = {"name": name, "folder": member.name.split("/")[0], "size": len(data)}
            row |= describe(data)
            count = row["kinds"].get("C.TIF", 0)
            medicinal = {"A61P", "C07D"} <= set(row["classes"])
            wanted = medicinal and STRUCTURES[0] <= count <= STRUCTURES[1]
            row["kept"] = wanted and kept + len(data) <= KEPT_BYTES
            if row["kept"]:
                (folder / name).write_bytes(data)
                kept += len(data)
            rows.append(row)
            if source.at - told > 250_000_000:
                told = source.at
                rate = told / 1e6 / (time.perf_counter() - start)
                share = f"{100 * told / source.size:.0f}%"
                print(f"{share}, {rate:.1f} MB/s, {kept / 1e6:.0f} MB kept", flush=True)
    (DATA / f"{week}.json").write_text(json.dumps(rows))
    report(week)


def report(week: str) -> None:
    rows = json.loads((DATA / f"{week}.json").read_text())
    medicinal = [row for row in rows if {"A61P", "C07D"} <= set(row["classes"])]
    print(f"{len(rows)} patents, {len(medicinal)} classed in both A61P and C07D")
    for label, group in (("all", rows), ("medicinal", medicinal)):
        total: Counter[str] = Counter()
        for row in group:
            total.update(row["kinds"])
        drawn = [row for row in group if row["kinds"].get("C.TIF")]
        full = sum(row["kinds"].get("C.MOL", 0) >= row["kinds"]["C.TIF"] for row in drawn)
        print(
            f"{label}: {len(drawn)} with drawn structures; {total['C.TIF']} pictures, "
            f"{total['C.CDX']} CDX, {total['C.MOL']} MOL; every picture has a MOL in {full}"
        )
    for row in sorted((r for r in rows if r["kept"]), key=lambda r: -r["kinds"]["C.TIF"]):
        counts = " ".join(f"{k} {row['kinds'].get(f'C.{k}', 0)}" for k in ("TIF", "CDX", "MOL"))
        print(f"  {row['name'][:10]} {row['size'] / 1e6:6.1f} MB  {counts}  {row['title'][:60]}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = parser.add_subparsers(dest="step", required=True)
    one = steps.add_parser("scan")
    one.add_argument("year")
    one.add_argument("week")
    steps.add_parser("report").add_argument("week")
    args = parser.parse_args()
    if args.step == "scan":
        scan(args.year, args.week)
    else:
        report(args.week)


if __name__ == "__main__":
    main()
