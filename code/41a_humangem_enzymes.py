#!/usr/bin/env python3
"""41a_humangem_enzymes.py - metabolite -> enzyme genes from Human-GEM (run 3).

For every Human-GEM metabolite (compartment-free identifier), the Ensembl genes of every reaction in which it is a
reactant or product (gene-protein-reaction rules, fbc package), with its HMDB, KEGG and ChEBI cross-references from the
SBML annotation. Output: data/genes/humangem_metabolite_enzymes.tsv (one row per metabolite).
Usage (from ~/pmbrain):  python code/41a_humangem_enzymes.py [path/to/Human-GEM.xml]
Without an argument the first existing file among the candidates below is used.
"""
import re, sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

CANDIDATES = ["raw/Human-GEM.xml", "Human-GEM.xml", str(Path.home() / "Human-GEM.xml"), str(Path.home() / "pmbrain/raw/Human-GEM.xml")]
path = Path(sys.argv[1]) if len(sys.argv) > 1 else next((Path(c) for c in CANDIDATES if Path(c).exists()), None)
if path is None or not path.exists():
    sys.exit("Human-GEM.xml not found; give its path: python code/41a_humangem_enzymes.py /path/to/Human-GEM.xml")
OUT = Path("data/genes/humangem_metabolite_enzymes.tsv")

def local(tag):                       # strip the XML namespace
    return tag.rsplit("}", 1)[-1]

root = ET.parse(path).getroot()
model = next(e for e in root if local(e.tag) == "model")
lists = {local(e.tag): e for e in model}

# gene products: fbc id -> Ensembl gene (label or id)
gp = {}
for g in lists.get("listOfGeneProducts", []):
    a = {local(k): v for k, v in g.attrib.items()}
    ens = next((x for x in (a.get("label", ""), a.get("id", "")) if re.match(r"^ENSG\d+", x)), None)
    if ens:
        gp[a["id"]] = re.match(r"^(ENSG\d+)", ens).group(1)

# species: id -> (metabolite base id, name, cross-references)
species = {}
for sp in lists["listOfSpecies"]:
    a = {local(k): v for k, v in sp.attrib.items()}
    sid = a["id"]; base = re.sub(r"^M_", "", sid); base = base[:-1] if re.match(r"^MAM\d+[a-z]$", base) else base
    refs = defaultdict(set)
    for el in sp.iter():
        if local(el.tag) == "li":
            uri = next((v for k, v in el.attrib.items() if local(k) == "resource"), "")
            for key, pat in (("hmdb", r"hmdb[:/](HMDB\d+)"), ("kegg", r"kegg\.compound[:/](C\d{5})"), ("chebi", r"(CHEBI:\d+)")):
                m = re.search(pat, uri, re.I)
                if m: refs[key].add(m.group(1).upper())
    species[sid] = (base, a.get("name", ""), refs)

def genes_of(assoc):
    return {gp[v] for el in assoc.iter() for k, v in el.attrib.items() if local(k) == "geneProduct" and v in gp}

met_genes = defaultdict(set); met_rxn = defaultdict(int)
for r in lists["listOfReactions"]:
    assoc = next((e for e in r if local(e.tag) == "geneProductAssociation"), None)
    genes = genes_of(assoc) if assoc is not None else set()
    mets = {species[e.attrib["species"]][0] for lst in r if local(lst.tag) in ("listOfReactants", "listOfProducts")
            for e in lst if e.attrib.get("species") in species}
    for m in mets:
        met_rxn[m] += 1; met_genes[m] |= genes

refs_by_met = defaultdict(lambda: defaultdict(set)); names = {}
for base, name, refs in species.values():
    names.setdefault(base, name)
    for k, v in refs.items(): refs_by_met[base][k] |= v

OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w") as f:
    f.write("gem_metabolite\tname\thmdb\tkegg\tchebi\tn_reactions\tn_genes\tgenes\n")
    for m in sorted(met_rxn):
        r = refs_by_met[m]
        f.write("\t".join([m, names.get(m, ""), "|".join(sorted(r["hmdb"])), "|".join(sorted(r["kegg"])), "|".join(sorted(r["chebi"])),
                           str(met_rxn[m]), str(len(met_genes[m])), "|".join(sorted(met_genes[m]))]) + "\n")
n_hmdb = sum(1 for m in met_rxn if refs_by_met[m]["hmdb"]); n_kegg = sum(1 for m in met_rxn if refs_by_met[m]["kegg"])
print(f"Human-GEM: {path} | gene products {len(gp)} | metabolites {len(met_rxn)} (with HMDB {n_hmdb}, KEGG {n_kegg}) | "
      f"with >= 1 gene {sum(1 for m in met_genes if met_genes[m])} -> {OUT}")
