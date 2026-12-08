"""Validate regenerated tables in results/ against Draft/Draft_1208_revised_XH.docx.

Uses only the Python standard library (zipfile + xml.etree.ElementTree), reading
the accepted-changes view (ignoring w:del elements) of all six tables:
Table 1, Table 2, Table S1, Table S2, Table S3 and Table S4.
"""
from collections import Counter
import csv
import os
import re
import xml.etree.ElementTree as ET
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = ROOT
DOC = os.path.join(os.path.dirname(ROOT), "Draft", "Draft_1208_revised_XH.docx")
W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"


def qn(tag):
    return f"{{{W_NS}}}{tag}"


def rec_text(el):
    if el.tag == qn("del"):
        return ""
    if el.tag == qn("t"):
        return el.text or ""
    if el.tag == qn("tab"):
        return "\t"
    if el.tag == qn("br"):
        return "\n"
    return "".join(rec_text(child) for child in el)


def read_docx_tables(path):
    with zipfile.ZipFile(path, "r") as z:
        root = ET.fromstring(z.read("word/document.xml"))
    body = root.find(qn("body"))
    tables = []
    for tbl in body.findall(qn("tbl")):
        rows = []
        for tr in tbl.findall(qn("tr")):
            row = []
            for tc in tr.findall(qn("tc")):
                paras = [rec_text(p).strip() for p in tc.findall(qn("p"))]
                row.append(" ".join(p for p in paras if p))
            rows.append(row)
        tables.append(rows)
    return tables


def num(s):
    if s is None:
        return None
    s = str(s).strip().replace("\u2212", "-").replace("−", "-").replace(",", "")
    s = re.sub(r"\(partial\)", "", s, flags=re.IGNORECASE)
    s = re.sub(r"\s+", "", s)
    if s in ("", "-", "—", "notannotated", "NA", "n/a"):
        return None
    try:
        return float(s)
    except ValueError:
        return s


def read_csv(p):
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


tables = read_docx_tables(DOC)
checks = []


def add(cat, item, field, paper, comp, tol=0.0, note=""):
    p = num(paper)
    c = num(comp)
    if isinstance(p, (int, float)) and isinstance(c, (int, float)):
        ok = abs(p - c) <= tol
    else:
        ok = str(paper).strip() == str(comp).strip()
    checks.append(dict(category=cat, item=item, field=field, paper=paper, computed=comp,
                       status="PASS" if ok else "FAIL", note=note))


# Table 1
rows = read_csv(os.path.join(REPO, "results/Table1_gene_organization.csv"))
by = {r["Gene"]: r for r in rows}
name_map = {"12S rRNA": "12S", "16S rRNA": "16S", "CR": "CR", "Control region": "CR"}
for cells in tables[0][1:]:
    gene = name_map.get(cells[0], cells[0])
    o = by.get(gene)
    if not o:
        checks.append(dict(category="Table 1", item=gene, field="row", paper="present", computed="missing", status="FAIL", note=""))
        continue
    pos = cells[1].replace(",", "")
    m = re.match(r"(\d+)[–-](\d+)", pos)
    if m:
        add("Table 1", gene, "start", float(m.group(1)), o["Start"])
        add("Table 1", gene, "end", float(m.group(2)), o["End"])
    add("Table 1", gene, "length", cells[2], o["Length_bp"])
    add("Table 1", gene, "strand", cells[3], o["Strand"])
    ss = cells[4]
    if ss and "/" in ss:
        a, b = ss.split("/", 1)
        add("Table 1", gene, "start codon", a, o["Start_codon"])
        add("Table 1", gene, "stop codon", b, o["Stop_codon"])
    add("Table 1", gene, "anticodon", cells[5], o["Anticodon"])
    add("Table 1", gene, "spacer (after gene)", cells[6], o["Spacer_after_nt"])

# Table 2
rows = read_csv(os.path.join(REPO, "results/Table2_base_composition.csv"))
by = {r["Region"]: r for r in rows}
region_map = {
    "PCGs": "PCGs (all)",
    "1st codon position": "PCGs 1st codon",
    "2nd codon position": "PCGs 2nd codon",
    "3rd codon position": "PCGs 3rd codon",
}
for cells in tables[1][1:]:
    reg = region_map.get(cells[0], cells[0])
    o = by.get(reg)
    if not o:
        checks.append(dict(category="Table 2", item=reg, field="row", paper="present", computed="missing", status="FAIL", note=""))
        continue
    for field, idx, tol in [
        ("Length", 1, 0), ("A", 2, 0.01), ("T", 3, 0.01), ("G", 4, 0.01),
        ("C", 5, 0.01), ("AT", 6, 0.01), ("AT_skew", 7, 0.001), ("GC_skew", 8, 0.001),
    ]:
        add("Table 2", reg, field, cells[idx], o[field], tol)

# Table S1
rows = read_csv(os.path.join(REPO, "results/mitogenome_summary.csv"))
by = {re.sub(r"\.\d+$", "", r["Accession"]): r for r in rows}
by["QB030438"] = rows[0]
for cells in tables[2][1:]:
    acc = re.sub(r"\.\d+$", "", cells[1])
    o = by.get(acc)
    if not o:
        checks.append(dict(category="Table S1", item=acc, field="row", paper="present", computed="missing", status="FAIL", note=""))
        continue
    add("Table S1", acc, "length", cells[2], o["Length"])
    add("Table S1", acc, "A+T", cells[3], o["AT"], 0.01)
    add("Table S1", acc, "AT-skew", cells[4], o["AT_skew"], 0.001)
    add("Table S1", acc, "GC-skew", cells[5], o["GC_skew"], 0.001)
    cr = cells[6]
    if "not annotated" in cr.lower():
        add("Table S1", acc, "CR length", "", o["CR_length"] or "", 0)
    elif o["CR_length"] in ("", None):
        checks.append(dict(category="Table S1", item=acc, field="CR length", paper=cr,
                           computed="missing from features.txt", status="FAIL",
                           note="D-loop not annotated in GenBank record"))
    else:
        add("Table S1", acc, "CR length", cr, o["CR_length"])

# Table S2
rows = read_csv(os.path.join(REPO, "results/TableS2_tRNA_GU_by_arm.csv"))
by = {r["tRNA"]: r for r in rows}
for cells in tables[3][1:]:
    name = cells[0]
    if name.startswith("Total"):
        vals = [sum(int(x[k] or 0) for x in rows) for k in ("acceptor_GU", "DHU_GU", "anticodon_GU", "TPsiC_GU", "total_GU")]
        for field, idx, val in zip(("acceptor", "DHU", "anticodon", "TPsiC", "total"), (2, 3, 4, 5, 6), vals):
            add("Table S2", "Total (22 tRNAs)", field, cells[idx], val)
        continue
    o = by.get(name)
    if not o:
        checks.append(dict(category="Table S2", item=name, field="row", paper="present", computed="missing", status="FAIL", note=""))
        continue
    for field, idx, col in [
        ("acceptor", 2, "acceptor_GU"), ("DHU", 3, "DHU_GU"), ("anticodon", 4, "anticodon_GU"),
        ("TPsiC", 5, "TPsiC_GU"), ("total", 6, "total_GU"),
    ]:
        add("Table S2", name, field, cells[idx], o[col])

# Table S3
rows = read_csv(os.path.join(REPO, "results/TableS3_variable_sites.csv"))
by = {r["gene"]: r for r in rows}
for cells in tables[4][1:]:
    gene = cells[0]
    o = by.get(gene)
    if not o:
        checks.append(dict(category="Table S3", item=gene, field="row", paper="present", computed="missing", status="FAIL", note=""))
        continue
    for field, idx, col in [
        ("alignment length", 1, "aligned_length"), ("conserved", 2, "conserved"),
        ("variable", 3, "variable"), ("parsimony informative", 4, "parsimony_informative"),
        ("Pi %", 5, "Pi_%"), ("mean p", 6, "Megophryinae_mean_p_%"),
    ]:
        add("Table S3", gene, field, cells[idx], o[col])

# Table S4
rows = read_csv(os.path.join(REPO, "results/TableS4_BEAST_node_ages.csv"))
s4_rows = tables[5][1:]
assert len(s4_rows) == len(rows), f"Table S4 row count mismatch: paper={len(s4_rows)}, computed={len(rows)}"
for cells, o in zip(s4_rows, rows):
    label = cells[0]
    med_tol = 0.01 if float(o["Median_Ma"]) < 1 else 0.1
    add("Table S4", label, "Median age (Ma)", cells[2], o["Median_Ma"], med_tol)
    m_hpd = re.match(r"([0-9.]+)[–-]([0-9.]+)", cells[3].replace(" ", ""))
    if m_hpd:
        add("Table S4", label, "95% HPD low (Ma)", m_hpd.group(1), o["HPD95_low_Ma"], med_tol)
        add("Table S4", label, "95% HPD high (Ma)", m_hpd.group(2), o["HPD95_high_Ma"], med_tol)
    add("Table S4", label, "PP", cells[4], o["Posterior"], 0.01)

fails = [c for c in checks if c["status"] == "FAIL"]
cats = Counter(c["category"] for c in checks)
fail_cats = Counter(c["category"] for c in fails)
for cat in ("Table 1", "Table 2", "Table S1", "Table S2", "Table S3", "Table S4"):
    n = cats[cat]
    f = fail_cats[cat]
    print(f"{cat:10s}: {n - f:3d}/{n:3d} PASS ({f} FAIL)")
print(f"TOTAL     : {len(checks) - len(fails)}/{len(checks)} PASS ({len(fails)} FAIL)")
for c in fails:
    print(c["category"], "|", c["item"], "|", c["field"], "| paper=", c["paper"], "| computed=", c["computed"], "|", c["note"])
