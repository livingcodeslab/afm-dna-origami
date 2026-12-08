"""Summarize strand topology of the bundled caDNAno v2 design (no bases needed)."""
import json
from pathlib import Path

design = json.loads(Path(__file__).with_name("2D_Sharp_Triangle.json").read_text())
print(f"{len(design['vstrands'])} virtual helices")
for field in ("scaf", "stap"):
    sites = {
        (v["num"], i): (tuple(links[:2]), tuple(links[2:]), 1 + v["skip"][i] + v["loop"][i])
        for v in design["vstrands"]
        for i, links in enumerate(v[field])
        if links != [-1] * 4
    }
    missing = (-1, -1)
    starts = [site for site, (prev, _, _) in sites.items() if prev == missing]
    seen, lengths = set(), []
    for site in starts:
        n, prev = 0, missing
        while site != missing:
            if site not in sites or site in seen or sites[site][0] != prev:
                raise ValueError(f"Invalid {field} link at {site}")
            seen.add(site)
            _, nxt, bases = sites[site]
            n += bases
            prev, site = site, nxt
        lengths.append(n)
    if len(seen) != len(sites):
        raise ValueError(f"Unvisited {field} sites (possible circular route)")
    print(f"{field}: {len(lengths)} strands, {sum(lengths)} nt total, "
          f"{min(lengths)}–{max(lengths)} nt per strand")
