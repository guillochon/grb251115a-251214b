"""Pull arXiv metadata (title, first author, year, DOI, journal ref) for every paper cited in the
lensed-GRB literature-context follow-up, and write refs.csv. Uses only the public arXiv API."""
import csv, time, urllib.request, xml.etree.ElementTree as ET

IDS = [
    "astro-ph/9401047", "astro-ph/9401046", "0912.3928", "1406.3102", "2006.07095",
    "2103.15414", "2105.05764", "2105.00585", "2107.10796", "2107.11050", "2110.06065",
    "2112.07288", "2205.02982", "2205.05278", "2301.09436", "2508.21413",
    "2503.19977", "2604.06311", "1011.4498", "1401.0548", "2511.19419", "0804.0250",
]
NS = {"a": "http://www.w3.org/2005/Atom", "x": "http://arxiv.org/schemas/atom"}
rows = []
for i in range(0, len(IDS), 10):
    url = "http://export.arxiv.org/api/query?max_results=50&id_list=" + ",".join(IDS[i:i + 10])
    root = ET.fromstring(urllib.request.urlopen(url, timeout=60).read())
    for e in root.findall("a:entry", NS):
        aid = e.find("a:id", NS).text.rsplit("/abs/", 1)[1]
        g = lambda p: (e.find(p, NS).text.strip() if e.find(p, NS) is not None else "")
        rows.append(dict(arxiv=aid, year=g("a:published")[:4],
                         first_author=e.find("a:author/a:name", NS).text,
                         n_authors=len(e.findall("a:author", NS)),
                         title=" ".join(g("a:title").split()),
                         doi=g("x:doi"), journal_ref=" ".join(g("x:journal_ref").split())))
    time.sleep(3)
with open("refs.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows:
    print(r["arxiv"], r["year"], r["first_author"], "|", r["title"][:80], "|", r["journal_ref"], r["doi"])
print(len(rows), "of", len(IDS))
