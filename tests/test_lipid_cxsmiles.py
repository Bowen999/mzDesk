"""Lipid Short Name: the two CXSMILES of the "Structure as CXSMILES" block (mzdesk/lipid/cxsmiles.py).

Illustrative = the drawn structure as a plain SMILES. From the name = only what the name gives; open C=C positions are Sg:n runs of single sp3 CH2
atoms (+ constrain(...)), open group positions are m: bonds from a * component, open sn order is $snN$ labels (+ swappable(...)).

Checks on every name of the lipid fixtures:
  1. RDKit reads every "From the name" string, with the Sgroups / m: bonds / labels the string says;
  2. CDK 2.9 (the reference CXSMILES parser, the one LipidOracle validates against) reads it with the same counts (skipped without the jar or
     without a java on PATH that runs a single-file source program, i.e. a JDK 11 or newer);
  3. expanding the string with the choice that reproduces the illustrative defaults (run lengths, one atom per m: group, the drawn sn order)
     gives the illustrative molecule, stereo compared only where the name version keeps it, and the formula of the name;
  4. each name gives a string or one reason from the fixed set, never an exception;
  5. the two tabs agree: the drawing notes an sn or chain-role assumption exactly when the name version labels the sn positions or gives
     no string (with the sn_positions / chain_role reason), and a drawing that lists nothing is the name version.
"""
import json
import random
import re
import shutil
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import pytest
from rdkit import Chem

from mzdesk import spec
from mzdesk.api.runners.lipid import cxsmiles_output, run_lipid_short_name
from mzdesk.lipid import cxsmiles, structure as ls, texts
from mzdesk.lipid_name_map import normalize

HERE = Path(__file__).parent
REPO = HERE.parent
FIXTURES = HERE / "fixtures" / "lipid"
JAR = REPO / "mzdesk" / "lib" / "MetFragCommandLine-2.5.2.jar"
CHECKER = HERE / "tools" / "CxsmilesCheck.java"


def _corpus():
    names = list(json.loads((FIXTURES / "illustration_golden.json").read_text(encoding="utf-8")))
    names += [w["input"] for w in json.loads((FIXTURES / "name_map_golden.json").read_text(encoding="utf-8"))["results"]]
    names += list(json.loads((FIXTURES / "reference_formulas.json").read_text(encoding="utf-8")))
    names += list(json.loads((FIXTURES / "lipidmaps_reference_structures.json").read_text(encoding="utf-8")))
    return [n for n in dict.fromkeys(names) if isinstance(n, str) and normalize(n)["status"] == "ok"]


CORPUS = _corpus()

# Generated glycerolipid names, most with an open sn order (chains joined by _), some with the sn order written (/): chains that differ only in
# length (18:1 / 20:1), given and open positions, ether chains, free OH positions (DG), the same chain at sn-1 and sn-3. The fixture corpus has
# few such names.
SN_SITES = {"PC": 2, "PE": 2, "PS": 2, "PG": 2, "PI": 2, "PA": 2, "MGDG": 2, "DGDG": 2, "SQDG": 2, "DGTS": 2, "DG": 3, "TG": 3, "CL": 4}
SN_CHAINS = {"PC": 2, "PE": 2, "PS": 2, "PG": 2, "PI": 2, "PA": 2, "MGDG": 2, "DGDG": 2, "SQDG": 2, "DGTS": 2, "DG": 2, "TG": 3, "CL": 4}
SN_POOL = ["16:0", "18:0", "20:0", "16:1", "18:1", "20:1", "22:1", "18:2", "20:2", "20:3", "20:4", "22:4", "22:6",
           "18:1(9Z)", "18:1(11Z)", "20:1(11Z)", "18:2(9Z,12Z)", "18:1(9)", "20:4(5Z,8Z,11Z,14Z)"]
ETHERS = {"PC": ["O-16:0", "O-18:1"], "PE": ["O-16:0", "P-18:0", "P-16:0"], "TG": ["O-16:0"]}


def _generated(n=600, seed=1213):
    rnd, out = random.Random(seed), []
    while len(out) < n:
        cls = rnd.choice(sorted(SN_CHAINS))
        pool = rnd.sample(SN_POOL, 3)                          # few chains per name, so repeats and same-atom pairs are common
        chains = [rnd.choice(pool) for _ in range(SN_CHAINS[cls])]
        if cls in ETHERS and rnd.random() < 0.25:
            chains[0] = rnd.choice(ETHERS[cls])
        name = "%s %s" % (cls, ("/" if rnd.random() < 0.3 else "_").join(chains))
        if name not in out and normalize(name)["status"] == "ok":
            out.append(name)
    return out


GENERATED = _generated()


@lru_cache(maxsize=None)
def both(name):
    """(normalize result, Illustration or None, NameCx) of a name."""
    r = normalize(name)
    try:
        ill = ls.illustrate(r, name)
    except ls.Unsupported:
        ill = None
    return r, ill, cxsmiles.build_from_name(r, name, ill)


def written(names=CORPUS):
    return [(n, both(n)[2].text) for n in names if both(n)[2].text]


# ---------------------------------------------------------------- reading a CXSMILES (only what this module writes)
def parse_cx(text):
    """-> (SMILES, {"labels": {atom: label}, "m": [(dummy, [atoms])], "sg": [(atom, label)], "constrain": [([labels], total)], "swappable": [...]})."""
    smiles, sep, rest = text.partition(" |")
    out = {"labels": {}, "m": [], "sg": [], "constrain": [], "swappable": []}
    if not sep:
        assert " " not in smiles, text
        return smiles, out
    block, sep, tail = rest.partition("|")
    assert sep, text
    for f in block.split(","):
        if f.startswith("$"):
            assert f.endswith("$") and len(f) > 1
            out["labels"] = {i: x for i, x in enumerate(f[1:-1].split(";")) if x}
        elif f.startswith("m:"):
            _, d, cands = f.split(":")
            out["m"].append((int(d), [int(x) for x in cands.split(".")]))
        elif f.startswith("Sg:"):
            _, kind, atom, label, conn = f.split(":")
            assert kind == "n" and conn == "ht", f
            out["sg"].append((int(atom), label))
        else:
            raise AssertionError("unexpected field %r" % f)
    for tok in tail.split():
        m = re.fullmatch(r"constrain\(([a-z]+(?:\+[a-z]+)*)=(\d+)\)", tok)
        s = re.fullmatch(r"swappable\(([^()]+)\)", tok)
        assert m or s, tok
        if m:
            out["constrain"].append((m.group(1).split("+"), int(m.group(2))))
        else:
            out["swappable"] = s.group(1).split(",")
    return smiles, out


def expand(text, runs, picks, perm=None):
    """A name-version CXSMILES -> one plain molecule: each Sg run atom repeated runs[label] times (0 = left out), each * group bonded to
    picks[dummy] = (candidate atom, which copy of it when it is a run atom, counted from its neighbour that comes first in the string),
    and the substituents of the labelled sn oxygens moved by
    perm {label: label it moves to}."""
    smiles, cx = parse_cx(text)
    given = Chem.MolFromSmiles(smiles, sanitize=False)      # keep every configuration as written: RDKit drops glycerol C2 on reading when its two
    Chem.SanitizeMol(given)                                 # sides are written the same (runs of other totals, open C=C), which the expansion can undo
    mol = Chem.RWMol(given)
    Chem.SetBondStereoFromDirections(mol)                   # C=C stereo relative to explicit neighbours, so it survives the edits
    for b in mol.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
    doomed = []
    if perm:
        sites = {label: o for o, label in cx["labels"].items()}
        dist = Chem.GetDistanceMatrix(mol)
        sub = {}
        for label, o in sites.items():
            nbrs = [n.GetIdx() for n in mol.GetAtomWithIdx(o).GetNeighbors()]
            glycerol = min(nbrs, key=lambda n: min(dist[n][x] for lab, x in sites.items() if lab != label))
            sub[label] = next((n for n in nbrs if n != glycerol), None)
        for label, o in sites.items():
            if sub[label] is not None:
                mol.RemoveBond(o, sub[label])
        for label, s in sub.items():
            if s is not None:
                mol.AddBond(sites[perm.get(label, label)], s, Chem.BondType.SINGLE)

    def restereo(at, old, new):
        for b in mol.GetAtomWithIdx(at).GetBonds():
            if b.GetBondType() == Chem.BondType.DOUBLE and b.GetStereo() != Chem.BondStereo.STEREONONE and old in b.GetStereoAtoms():
                b.SetStereoAtoms(*[new if x == old else x for x in b.GetStereoAtoms()])

    copies = {}
    for atom, label in cx["sg"]:
        n = runs[label]
        a, b = sorted(x.GetIdx() for x in mol.GetAtomWithIdx(atom).GetNeighbors())       # copies run from the neighbour written first
        if n == 0:
            mol.AddBond(a, b, Chem.BondType.SINGLE)
            restereo(a, atom, b)
            restereo(b, atom, a)
            doomed.append(atom)
            copies[atom] = []
            continue
        chain = [atom] + [mol.AddAtom(Chem.Atom(6)) for _ in range(n - 1)]
        if n > 1:
            mol.RemoveBond(atom, b)
            for x, y in zip(chain, chain[1:]):
                mol.AddBond(x, y, Chem.BondType.SINGLE)
            mol.AddBond(chain[-1], b, Chem.BondType.SINGLE)
            restereo(b, atom, chain[-1])
        copies[atom] = chain
    for dummy, cands in cx["m"]:
        cand, k = picks[dummy]
        assert cand in cands
        target = copies.get(cand, [cand])[k]
        (bond,) = mol.GetAtomWithIdx(dummy).GetBonds()
        mol.AddBond(target, bond.GetOtherAtomIdx(dummy), bond.GetBondType())
        doomed.append(dummy)
    for i in sorted(doomed, reverse=True):
        mol.RemoveAtom(i)
    out = mol.GetMol()
    Chem.SanitizeMol(out)
    Chem.AssignStereochemistry(out, force=True, cleanIt=False)
    return Chem.MolFromSmiles(Chem.MolToSmiles(out))


def _parity(seq, ref):
    """0 when seq is an even permutation of ref, 1 when odd."""
    seq, odd = list(seq), 0
    for i, x in enumerate(ref):
        j = seq.index(x)
        if j != i:
            seq[i], seq[j] = seq[j], seq[i]
            odd ^= 1
    return odd


_FLIP = {Chem.ChiralType.CHI_TETRAHEDRAL_CW: Chem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW: Chem.ChiralType.CHI_TETRAHEDRAL_CW}
_CIS = {Chem.BondStereo.STEREOZ: Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOCIS: Chem.BondStereo.STEREOCIS,
        Chem.BondStereo.STEREOE: Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOTRANS: Chem.BondStereo.STEREOTRANS}


def _filled(expanded, drawn, match):
    """The expansion with the drawing's stereo copied onto its open stereo elements (drawn atom i = expanded atom match[i]); what it had stays."""
    m = Chem.RWMol(expanded)
    for a in drawn.GetAtoms():
        tag = a.GetChiralTag()
        e = m.GetAtomWithIdx(match[a.GetIdx()])
        if tag in _FLIP and e.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            mine = [b.GetOtherAtomIdx(e.GetIdx()) for b in e.GetBonds()]
            theirs = [match[b.GetOtherAtomIdx(a.GetIdx())] for b in a.GetBonds()]
            e.SetChiralTag(_FLIP[tag] if _parity(theirs, mine) else tag)
    for b in drawn.GetBonds():
        if b.GetStereo() not in _CIS:
            continue
        e = m.GetBondBetweenAtoms(match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()])
        if e.GetStereo() in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY):
            s1, s2 = (match[x] for x in b.GetStereoAtoms())          # Z / E are relative to the stereo atoms RDKit picks (the CIP-highest neighbours)
            if e.GetBeginAtom().GetIdx() != match[b.GetBeginAtomIdx()]:
                s1, s2 = s2, s1
            e.SetStereoAtoms(s1, s2)
            e.SetStereo(_CIS[b.GetStereo()])
    return Chem.MolToSmiles(Chem.MolFromSmiles(Chem.MolToSmiles(m)))      # read back: a centre that the filling made symmetric loses its tag


def same_molecule_open_stereo(expanded, drawn):
    """The drawing is the expansion with some of its open stereo filled in: same constitution, and for some atom mapping, copying the
    drawing's stereo onto the stereo elements the expansion leaves open gives the drawing. So every stereo element the expansion has is in
    the drawing, and the drawing may have more (what the name leaves open). A centre that is a stereocentre only while a C=C geometry is
    open (TG 18:1(9Z)/16:0/18:1: sn-1 9Z, sn-3 open) may lose its tag once the drawing's Z is filled in."""
    if Chem.MolToSmiles(expanded, isomericSmiles=False) != Chem.MolToSmiles(drawn, isomericSmiles=False):
        return False
    target = canon(Chem.MolToSmiles(drawn))
    for match in expanded.GetSubstructMatches(drawn, uniquify=False, useChirality=False, maxMatches=100000):
        if _filled(expanded, drawn, match) == target:
            return True
    return False


def canon(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def expand_default(name):
    _, _, nc = both(name)
    return expand(nc.text, nc.runs, nc.picks)


# ---------------------------------------------------------------- 4. every name: a string or a reason
def test_every_fixture_name_gives_a_string_or_a_reason_from_the_fixed_set():
    assert len(CORPUS) > 900
    seen = set()
    for name in CORPUS:
        nc = both(name)[2]
        assert (nc.text is None) != (nc.reason is None), name
        assert nc.text or nc.reason in texts.CX_REASON_TEXT, (name, nc.reason)
        seen.add(nc.reason)
    assert len(written()) > 250
    assert {"species", "untyped_oxygen", "chain_role", "head_group", "no_template", "sn_positions"} <= seen


def test_the_reason_sentences_are_short_and_plain():
    assert set(texts.CX_REASON_TEXT) == {"species", "untyped_oxygen", "chain_role", "head_group", "sugar_template", "ester_position", "positions",
                                         "sn_positions", "group_on_open_chain", "group_open", "branched", "no_template", "no_structure"}
    for code, text in texts.CX_REASON_TEXT.items():
        assert text.endswith(".") and len(text) <= 100 and text[0].isupper() and "<" not in text, code


# ---------------------------------------------------------------- 1. RDKit reads every string, with what the string says
def test_rdkit_reads_every_name_version_with_its_sgroups_labels_and_m_bonds():
    for name, text in written():
        mol = Chem.MolFromSmiles(text)
        assert mol is not None, (name, text)
        _, cx = parse_cx(text)
        sru = [sg for sg in Chem.GetMolSubstanceGroups(mol) if sg.GetProp("TYPE") == "SRU"]
        assert sorted((list(sg.GetAtoms()), sg.GetProp("LABEL")) for sg in sru) == sorted(([a], lab) for a, lab in cx["sg"]), name
        assert {a.GetIdx(): a.GetProp("atomLabel") for a in mol.GetAtoms() if a.HasProp("atomLabel")} == cx["labels"], name
        mbonds = [b for b in mol.GetBonds() if b.HasProp("_MolFileBondEndPts")]
        assert len(mbonds) == len(cx["m"]), name
        tail = text.partition(" |")[2].partition("|")[2].strip()
        assert (mol.GetProp("_Name") if mol.HasProp("_Name") else "") == tail, name          # constrain / swappable are read as the title


def test_the_parts_are_where_the_scheme_puts_them():
    """Run atoms are sp3 CH2 between two single bonds; each m: starts at a * with one bond and lists sp3 carbons; sn labels sit on oxygens;
    labels are unique and swappable names exactly the labels; each run label is in one constrain."""
    for name, text in written():
        smiles, cx = parse_cx(text)
        mol = Chem.MolFromSmiles(smiles)
        for atom, _ in cx["sg"]:
            a = mol.GetAtomWithIdx(atom)
            assert a.GetSymbol() == "C" and a.GetTotalNumHs() == 2 and a.GetDegree() == 2, name
            assert all(b.GetBondType() == Chem.BondType.SINGLE for b in a.GetBonds()), name
        for dummy, cands in cx["m"]:
            d = mol.GetAtomWithIdx(dummy)
            assert d.GetAtomicNum() == 0 and d.GetDegree() == 1, name
            assert cands and all(mol.GetAtomWithIdx(c).GetSymbol() == "C" and
                                 mol.GetAtomWithIdx(c).GetHybridization() == Chem.HybridizationType.SP3 for c in cands), name
        labels = list(cx["labels"].values())
        assert all(mol.GetAtomWithIdx(i).GetSymbol() == "O" for i in cx["labels"]), name
        assert len(set(labels)) == len(labels) and sorted(cx["swappable"]) == sorted(labels), name
        in_constrain = [x for names, _ in cx["constrain"] for x in names]
        assert sorted(in_constrain) == sorted(lab for _, lab in cx["sg"]) and len(set(in_constrain)) == len(in_constrain), name
        assert ("|" in text) == bool(cx["sg"] or cx["m"] or cx["labels"]), name


# ---------------------------------------------------------------- 2. CDK reads every string
@lru_cache(maxsize=None)
def _java():
    """(java on PATH that can run the checker, None) or (None, why not). The checker is run as a single-file source program, which needs a
    JDK 11 or newer: the macOS /usr/bin/java stub without a JDK, a JRE without the compiler, or Java 8 cannot. Probed once."""
    java = shutil.which("java")
    if not java:
        return None, "no java on PATH"
    try:
        version = subprocess.run([java, "-version"], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.TimeoutExpired) as e:
        return None, "java on PATH does not start (%s)" % e
    said = (version.stderr + version.stdout).strip()
    if version.returncode != 0:
        return None, "java on PATH does not start: " + said[:200]
    with tempfile.TemporaryDirectory() as tmp:
        hello = Path(tmp) / "Hello.java"
        hello.write_text("public class Hello { public static void main(String[] a) { System.out.print(\"ok\"); } }\n", encoding="utf-8")
        try:
            run = subprocess.run([java, str(hello)], capture_output=True, text=True, timeout=120)
        except (OSError, subprocess.TimeoutExpired) as e:
            return None, "java on PATH cannot run a source file (%s)" % e
    if run.returncode != 0 or run.stdout != "ok":
        first = said.splitlines()[0] if said else "unknown version"
        return None, "java on PATH (%s) cannot run a single-file source program; a JDK 11 or newer is needed" % first
    return java, None


def _cdk(lines):
    if not JAR.is_file():
        pytest.skip("CDK check needs " + JAR.name)
    java, why = _java()
    if java is None:
        pytest.skip("CDK check needs Java: " + why)
    done = subprocess.run([java, "-cp", str(JAR), str(CHECKER)], input="\n".join(lines) + "\n", capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stderr[-2000:]
    return done.stdout.splitlines()


def test_cdk_reads_every_name_version_with_the_intended_counts():
    rows = written()
    out = _cdk([text for _, text in rows])
    assert len(out) == len(rows)
    for (name, text), line in zip(rows, out):
        status, *rest = line.split("\t")
        assert status == "OK", (name, line)
        sru, multicenter, labels, title = int(rest[0]), int(rest[1]), int(rest[2]), (rest[3] if len(rest) > 3 else "")
        _, cx = parse_cx(text)
        assert (sru, multicenter, labels) == (len(cx["sg"]), len(cx["m"]), len(cx["labels"])), (name, line)
        assert "|" not in title, (name, title)                  # CDK keeps an unreadable |...| layer as the title instead of failing


def test_the_cdk_checker_tells_a_bad_string_from_a_good_one():
    out = _cdk(["OC(=O)CC=CC |Sg:n:3:a:ht| constrain(a=1)", "CC(", "CCO |zz|"])
    assert out[0].split("\t")[:4] == ["OK", "1", "0", "0"] and out[1].startswith("ERROR") and out[2].split("\t")[4] == "|zz|"


# ---------------------------------------------------------------- 3. expanding with the default choice gives the drawing
def test_the_default_choice_satisfies_the_string():
    for name, text in written():
        nc = both(name)[2]
        _, cx = parse_cx(text)
        assert set(nc.runs) == {lab for _, lab in cx["sg"]} and all(n >= 0 for n in nc.runs.values()), name
        assert [(names, total) for names, total in cx["constrain"]] == nc.constrains, name
        assert all(sum(nc.runs[x] for x in names) == total for names, total in cx["constrain"]), name
        assert set(nc.picks) == {d for d, _ in cx["m"]} and all(nc.picks[d][0] in cands for d, cands in cx["m"]), name
        assert nc.labels == cx["labels"] and nc.swappable == cx["swappable"], name


def test_expanding_the_name_version_with_the_default_choice_gives_the_illustrative_molecule():
    checked = 0
    for name, text in written():
        r, ill, nc = both(name)
        assert ill is not None, name
        mol = expand_default(name)
        assert ls.drawn_elements(mol) == ls.expected_elements(r), name
        assert same_molecule_open_stereo(mol, ill.mol), (name, text, Chem.MolToSmiles(mol), ill.smiles)
        checked += 1
    assert checked > 250


def test_a_wrong_choice_does_not_give_the_drawing():
    """The comparison is not too loose: other run lengths (same total) move the C=C; a swap of the sn chains is another molecule."""
    r, ill, nc = both("PC 16:0_18:1")
    a, b = sorted(nc.runs)
    moved = expand(nc.text, {a: nc.runs[a] + 1, b: nc.runs[b] - 1}, nc.picks)
    assert ls.drawn_elements(moved) == ls.expected_elements(r) and not same_molecule_open_stereo(moved, ill.mol)
    swapped = expand(nc.text, nc.runs, nc.picks, perm={"sn1": "sn2", "sn2": "sn1"})
    assert not same_molecule_open_stereo(swapped, ill.mol)
    assert same_molecule_open_stereo(swapped, ls.illustrate("PC 18:1/16:0").mol)        # ... it is the other sn order, glycerol C2 left open


def test_stereo_the_name_version_adds_would_be_caught():
    drawn = ls.illustrate("PC 16:0/18:1(9Z)").mol
    plain = Chem.MolFromSmiles(Chem.MolToSmiles(drawn, isomericSmiles=False))
    assert same_molecule_open_stereo(plain, drawn) and not same_molecule_open_stereo(drawn, plain)      # open is fine, added is not
    s = Chem.MolToSmiles(drawn)
    i = s.index("@")
    flipped = Chem.MolFromSmiles(s[:i] + "@" + s[i + 2:] if s[i:i + 2] == "@@" else s[:i] + "@@" + s[i + 1:])
    assert not same_molecule_open_stereo(flipped, drawn)
    assert not same_molecule_open_stereo(Chem.MolFromSmiles(s.replace("\\", "/", 1)), drawn)       # E instead of Z


# ---------------------------------------------------------------- focused names
def cx_of(name):
    return both(name)[2]


def test_a_fully_given_name_has_no_block_and_is_the_drawing():
    nc = cx_of("PC 16:0/18:1(9Z)")
    assert "|" not in nc.text and nc.text == both("PC 16:0/18:1(9Z)")[1].smiles
    assert cx_of("PC 18:1(11Z)/16:0").text == both("PC 18:1(11Z)/16:0")[1].smiles
    assert cx_of("FA 18:1(9Z);12OH").text == both("FA 18:1(9Z);12OH")[1].smiles == canon("CCCCCCC(O)C/C=C\\CCCCCCCC(=O)O")     # ricinoleic acid, C12 open
    for name in ("TG 16:0/16:0/16:0", "TG 18:1(9Z)/16:0/18:1(9Z)"):       # sn-1 = sn-3: glycerol C2 is no stereocentre, no tag on it
        assert cx_of(name).text == both(name)[1].smiles and "@" not in cx_of(name).text, name


def _fully_given(name, ill):
    """Nothing in the drawing is assumed: no note, nothing shaded. The sn arrangement of a name with _ counts as given when the drawing does
    not note it (the same chain on every position that can swap, or one position left once the ether chain is at sn-1)."""
    return not (ill.assumptions or ill.db_atoms or ill.fg_atoms or ill.split_atoms or ill.sn_assumed)


# Names whose drawing lists nothing as assumed: they must give a string equal to the drawing
FULLY_GIVEN = ["PE-O 18:1(11Z)/18:1(9Z)", "PE-P 18:1(11Z)/18:1(9Z)", "PC-O 18:1(11Z)/18:1(9Z)", "PE-O 18:1(9Z)/18:1(9Z)", "PE O-18:1(9Z)/18:1(9Z)",
               "PE-O 18:0/18:0", "TG-O 16:0/16:0/16:0", "PC-O 16:0/16:0", "PE-P 18:0_18:0", "PE-O 18:1(9Z)_18:1(9Z)", "TG-O 16:0_16:0_16:0",
               "CL 16:0/16:0/18:1(11Z)/18:1(11Z)", "CL 16:0_16:0_16:0_16:0", "LPE-O 18:1(9Z)", "LPC-P 16:0", "LPC O-16:0", "MG O-16:0",
               "PC O-16:0_18:1(9Z)", "PE P-18:0_20:4(5Z,8Z,11Z,14Z)", "PC 16:0_16:0", "TG O-16:0_18:0_18:0", "TG 16:0_16:0_16:0"]

_SMILES_ATOM = re.compile(r"\[[^\]]*\]|Br|Cl|[BCNOPSFI]|[bcnops]|\*")


def _open_cc_centres(text):
    """Atoms (index = order in the string) whose configuration the string gives and RDKit drops on reading, because the two sides are
    written the same: each must become a stereocentre once the C=C with no geometry may differ (TG 18:1(9)/16:0/18:1(9): glycerol C2,
    when sn-1 is 9E and sn-3 9Z). An atom that does not is a stray mark and fails here."""
    given, read = Chem.MolFromSmiles(text, sanitize=False), Chem.MolFromSmiles(text)
    dropped = {a.GetIdx() for a in given.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
               and read.GetAtomWithIdx(a.GetIdx()).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED}
    if not dropped:
        return dropped
    probe = Chem.Mol(given)
    Chem.SanitizeMol(probe)
    k = 0
    for b in read.GetBonds():
        ends = (b.GetBeginAtom(), b.GetEndAtom())
        if b.GetBondType() == Chem.BondType.DOUBLE and b.GetStereo() == Chem.BondStereo.STEREONONE and \
                all(a.GetSymbol() == "C" and a.GetDegree() > 1 for a in ends):
            for a in ends:
                k += 1
                probe.GetAtomWithIdx(a.GetIdx()).SetAtomMapNum(k)
    Chem.AssignStereochemistry(probe, cleanIt=True, force=True)
    stray = [i for i in dropped if probe.GetAtomWithIdx(i).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED]
    assert not stray, (text, stray)
    return dropped


def _without_tags(text, atoms):
    """text with the @ / @@ of these atoms taken out ([C@H] -> C)."""
    out, last = [], 0
    for k, m in enumerate(_SMILES_ATOM.finditer(text)):
        if k in atoms:
            plain = m.group().replace("@", "")
            assert plain in ("[CH]", "[C]"), (text, m.group())
            out += [text[last:m.start()], "C"]
            last = m.end()
    return "".join(out) + text[last:]


def test_a_string_without_a_block_is_what_rdkit_writes_for_it_and_a_fully_given_name_is_the_drawing():
    """No stray stereo marks (a [C@H] RDKit drops on reading, like glycerol C2 of TG 16:0/16:0/16:0 used to have); the only marks RDKit
    drops are glycerol C2 kept because a C=C with no geometry can make the two sides differ. A name whose drawing lists nothing as
    assumed gives a string, and it is the drawing (for _ names: glycerol C2 configured as drawn)."""
    full = 0
    for name in CORPUS + GENERATED + FULLY_GIVEN:
        r, ill, nc = both(name)
        text = nc.text
        if text and "|" not in text and " " not in text:
            assert canon(text) == _without_tags(text, _open_cc_centres(text)), (name, text)
        if ill is not None and _fully_given(name, ill):
            assert text == ill.smiles, (name, nc.reason, text, ill.smiles)
            full += 1
    assert full > 60
    assert all(_fully_given(n, both(n)[1]) for n in FULLY_GIVEN)


# ---------------------------------------------------------------- the two tabs agree
# Drawing notes that say where the chains (or the free OH) sit on the glycerol is assumed: the sn notes (structure._sn_note, also
# "sn order in the name is not used"), the free OH of MLCL, the acyl positions of BMP. Role notes: which chain is the ether chain, base,
# N-acyl chain, hydroxy fatty acid, ... (cxsmiles._ROLE_NOTES).
SN_NOTES = ls.SN_ASSUMED_TEXTS + ("Missing acyl position assumed", "BMP drawn as")

# One or more names per rule: / orders the drawing follows only by the oxygens or written positions of chains with the same C:DB, and ones it
# cannot follow (an ether chain written after sn-1, CL reordered by normalize); the free OH of DG / MG; CL and MLCL with /; P- / O- given only
# in the class name; aliases with the same or opposite / orders; FAHFA with _; the sterol of SE; 0:0 placeholders.
TAB_NAMES = [
    "PC 18:0;12OH/18:0", "PC 18:0/18:0;12OH", "PC 16:0;OH/16:0", "TG 16:0/18:1(9Z);12OH/18:1(9Z)", "TG 16:0/18:0/16:0;OH", "PC 18:0;O/18:0",
    "NAPE 18:0;OH/18:0/18:0", "PC 16:0/O-16:0", "DG 16:0/O-16:0", "TG 16:0/O-16:0/16:0", "CL 18:0;OH/18:0;OH/18:0/18:0",
    "DG 16:0_16:0", "DG 18:1(9Z)_18:1(9Z)", "DG O-16:0_18:1", "DG-O 16:0_16:0", "DG 18:1_18:1", "DG 32:0", "MG 16:0", "MG O-16:0", "LPC 18:1",
    "LPE O-18:1", "CL 14:0/18:0/18:0/18:0", "CL 16:0/18:1/18:2/18:2", "CL 20:1(16Z)/20:1(2Z)/20:1(16Z)/20:1(2Z)", "CL 16:0/16:0/18:1/18:1",
    "MLCL 16:0/16:0/16:0", "MLCL 16:0_16:0_16:0", "BMP 18:1_18:1",
    "PE-P 18:0_20:4", "PE-P 18:0_18:4", "PC-P 20:0_14:1", "PC-P 20:0/16:0", "PE-P 18:0_16:1", "PE-P 18:0_18:0", "PE-P 18:1_18:1", "PE-P 38:4",
    "PC-P 16:0;OH/16:0", "PE-O 18:0_20:4", "PE-O 18:1(11Z)_18:1(9Z)", "PE-P 18:1(11Z)_18:1(9Z)", "PC-P 18:1_18:1(11Z)", "TG-O 18:1_18:1(9Z)_18:1",
    "DG-O 16:1_16:1(11Z)", "PE-O 18:1(11Z)/18:1(9Z)", "TG-O 16:0/18:1(9Z)/18:1(11Z)", "PE-O 18:2/18:2(12Z,15Z) | PE-O 18:2(8,11)_18:2(7Z,13Z)",
    "PE-O 18:1_18:1(9Z) | PE-O 18:1_18:1(11Z)", "TG-O 16:0_18:1_18:1",
    "PC 16:0/18:1(9Z) | PC 18:1(9Z)/16:0", "PC 18:1(9Z)/16:0 | PC 16:0/18:1(9Z)", "PC 18:1/16:0 | PC 16:0/18:1", "PC 18:1(9Z)/16:0 | PC 18:1/16:0",
    "TG 18:1/O-16:0/16:0 | TG 16:0/O-16:0/18:1", "PC 18:1/O-16:0 | PC O-16:0/18:1", "PC 18:0;OH/18:0 | PC 18:0/18:0;OH",
    "FAHFA 16:0_16:0", "FAHFA 16:0_18:0", "FAHFA 18:1(9Z)_18:1(11Z)", "FAHFA 16:0/18:0;12OH", "SE 28:3/28:2", "PC 18:1/0:0", "LPC 0:0/18:1",
    "DG 16:0/0:0/18:1",
]

_TAB_SAME_CDB = {"16:0": ["16:0", "16:0;OH", "16:0;3OH"], "18:0": ["18:0", "18:0;12OH", "18:0;OH", "18:0;9OH"],
                 "18:1": ["18:1", "18:1(9Z)", "18:1(11Z)", "18:1(9Z);12OH", "18:1;OH", "18:1(9)"], "20:4": ["20:4", "20:4(5Z,8Z,11Z,14Z)", "20:4;OH"]}
_TAB_POOL = ["16:0", "18:0", "18:1", "18:1(9Z)", "18:1(11Z)", "18:2", "20:4", "22:6", "14:0", "16:1(9Z)", "18:0;12OH", "16:0;OH"]


def _tab_generated(n=400, seed=1314):
    """Generated names for the same rules as TAB_NAMES: chains with the same C:DB that differ only in OH or written positions (with /, also with
    an ether chain somewhere), DG / MG / lyso with _, CL / MLCL, P- / O- only in the class name, aliases with the same or a shuffled / order
    (ether classes also with chains that differ only in positions), FAHFA with _, 0:0 placeholders, untyped oxygens."""
    rnd, out = random.Random(seed), []
    pick = rnd.choice
    while len(out) < n:
        kind = rnd.randrange(8)
        if kind == 0:
            cls = pick(["PC", "PE", "PG", "DG", "TG", "NAPE"])
            k = 3 if cls in ("TG", "NAPE") else 2
            chains = [pick(_TAB_SAME_CDB[pick(sorted(_TAB_SAME_CDB))] + _TAB_POOL[:3]) for _ in range(k)]
            if cls != "NAPE" and cls != "PG" and rnd.random() < 0.2:
                chains[rnd.randrange(k)] = pick(["O-16:0", "P-18:0", "O-18:1"])
            name = "%s %s" % (cls, "/".join(chains))
        elif kind == 1:
            cls = pick(["DG", "DG", "DG-O", "MG", "MG-O", "LPC", "LPE"])
            chains = [pick(_TAB_POOL) for _ in range(2 if cls.startswith("DG") else 1)]
            if cls == "DG" and rnd.random() < 0.3:
                chains[0] = pick(["O-16:0", "O-18:1", "P-18:0"])
            name = "%s %s" % (cls, "_".join(chains))
        elif kind == 2:
            cls = pick(["CL", "CL", "MLCL"])
            pool = rnd.sample(["14:0", "16:0", "18:0", "18:1", "18:2", "18:1(11Z)", "18:1(9Z)", "18:0;OH"], 2)
            name = "%s %s" % (cls, pick("/_").join(pick(pool) for _ in range(4 if cls == "CL" else 3)))
        elif kind == 3:
            cls = pick(["PE-P", "PC-P", "PE-O", "PC-O", "TG-O"])
            pool = _TAB_SAME_CDB[pick(sorted(_TAB_SAME_CDB))] if rnd.random() < 0.5 else _TAB_POOL
            name = "%s %s" % (cls, pick("/_").join(pick(pool) for _ in range(3 if cls == "TG-O" else 2)))
        elif kind == 4:
            cls = pick(["PC", "PE", "TG", "PE-O", "PC-P"])
            k = 3 if cls == "TG" else 2
            pool = _TAB_SAME_CDB[pick(sorted(_TAB_SAME_CDB))] if "-" in cls else _TAB_POOL[:8]
            chains = [pick(pool) for _ in range(k)]
            other = list(chains) if rnd.random() < 0.4 else rnd.sample(chains, k)
            name = "%s %s | %s %s" % (cls, "/".join(chains), cls, "/".join(other))
        elif kind == 5:
            name = "FAHFA %s_%s" % (pick(_TAB_POOL[:7]), pick(_TAB_POOL[:7]))
        elif kind == 6:
            a, b = pick(_TAB_POOL), pick(_TAB_POOL)
            name = pick(["BMP %s_%s" % (a, b), "PC %s/0:0" % a, "PC 0:0/%s" % a, "DG %s/0:0/%s" % (a, b), "LPC %s" % a])
        else:
            name = "%s %s_%s" % (pick(["PC", "PE", "DG"]), pick(["16:0;O", "18:0;O", "18:1;O2"]), pick(_TAB_POOL))
        if name not in out and normalize(name)["status"] == "ok":
            out.append(name)
    return out


TAB_GENERATED = _tab_generated()


def _notes(ill, prefixes):
    return [a for a in ill.assumptions if a.startswith(prefixes)]


def _drawing_gap(r, ill):
    """The case left where the drawing picks a chain role without a role note (structure.py; the name version is right to refuse with
    chain_role, and both tabs refuse or note something, so only the chain_role check below skips it). It is older than 1.2.13 and the name
    has no positions, so the drawing is left as it was:
      SE whose two chains could both be the sterol (SE 28:3/28:2, flag sterol_chain_unknown): structure._sterol_ester takes the one its
          skeletons fit (28:2) and notes only "Sterol skeleton from the carbon count", not which chain is the sterol.
    (FAHFA written with _ whose two chains differ only in written positions no longer picks: the drawing leaves those positions out.)"""
    return r["class_full"] == "ST-oacyl" and "sterol_chain_unknown" in r["flags"] and not _notes(ill, cxsmiles._ROLE_NOTES)


def test_the_two_tabs_agree_on_what_the_name_leaves_open():
    """The drawing notes an sn or chain-role assumption exactly when the name version leaves it open or gives no string:
      sn    $snN$ labels or the sn_positions reason only with an sn note in the drawing; an sn note only with labels or no string;
      role  the chain_role reason only with a role note in the drawing; a role note only with no string;
    and a drawing that lists and shades nothing is the string, while a string equal to the drawing comes with no sn or role note and nothing
    shaded (head-group notes such as "Inositol drawn without stereochemistry" are no assumption about the name)."""
    checked = gaps = 0
    for name in dict.fromkeys(CORPUS + GENERATED + FULLY_GIVEN + TAB_NAMES + TAB_GENERATED):
        r, ill, nc = both(name)
        if ill is None:
            continue
        sn, role = _notes(ill, SN_NOTES), _notes(ill, cxsmiles._ROLE_NOTES)
        what = (name, nc.reason, nc.text, ill.assumptions)
        if nc.labels or nc.reason == "sn_positions":
            assert sn, what
        if sn or ill.sn_assumed:
            assert nc.labels or nc.text is None, what
        if nc.reason == "chain_role" and not role:
            assert _drawing_gap(r, ill), what
            gaps += 1
        if role:
            assert nc.text is None, what
        if _fully_given(name, ill):
            assert nc.text == ill.smiles, what
        if nc.text == ill.smiles:
            assert not (sn or role or ill.db_atoms or ill.fg_atoms or ill.split_atoms or ill.sn_assumed), what
        checked += 1
    assert checked > 1500 and gaps < 20
    assert all(normalize(n)["status"] == "ok" and both(n)[1] is not None for n in TAB_NAMES)


@pytest.mark.parametrize("name, note, reason", [
    # / orders: followed when the chains differ only in oxygens or written positions; the drawing says when it cannot follow one
    ("PC 18:0;12OH/18:0", None, None), ("PC 18:0/18:0;12OH", None, None), ("TG 16:0/18:1(9Z);12OH/18:1(9Z)", None, None),
    ("PC 16:0/O-16:0", "sn order in the name is not used", "sn_positions"), ("TG 16:0/O-16:0/16:0", "sn order in the name is not used", "sn_positions"),
    # where the free OH of DG sits, the chains of one CL glycerol, aliases with opposite / orders: assumed in the drawing, labels or sn_positions
    ("DG 16:0_16:0", "sn positions assumed: sn-1 16:0, sn-2 16:0", "labels"), ("DG-O 16:0_16:0", "sn positions assumed: sn-1 O-16:0, sn-2 16:0", "labels"),
    ("CL 14:0/18:0/18:0/18:0", "sn positions assumed: sn-1 14:0, sn-2 18:0, sn-1' 18:0, sn-2' 18:0", "sn_positions"),
    ("PC 16:0/18:1(9Z) | PC 18:1(9Z)/16:0", "sn positions assumed: sn-1 16:0, sn-2 18:1(9Z)", "labels"),
    # which named chain is the P- chain: the drawing splits the total and says so
    ("PE-P 18:0_20:4", "Ether chain assumed: chains split from the total by the default rule", "chain_role"),
    ("PC-P 20:0/16:0", "Ether chain assumed: chains split from the total by the default rule", "chain_role"),
    # the ether chain is one of chains that differ only in written positions: the drawing leaves those positions out
    ("PE-O 18:1(11Z)_18:1(9Z)", "Positions in the name not used for 18:1(11Z), 18:1(9Z)", "positions"),
    ("PE-P 18:1(11Z)_18:1(9Z)", "Positions in the name not used for 18:1(11Z), 18:1(9Z)", "positions"),
    # FAHFA with _: which chain is the hydroxy fatty acid is not given; chains that differ only in written positions are drawn without them
    ("FAHFA 18:1(9Z)_18:1(11Z)", "Positions in the name not used for 18:1(9Z), 18:1(11Z)", "positions"),
    ("FAHFA 18:1_18:1(9Z)", "Positions in the name not used for 18:1(9Z)", "positions"),
])
def test_what_the_drawing_notes_is_what_the_name_version_leaves_open(name, note, reason):
    r, ill, nc = both(name)
    if note is None:
        assert not ill.assumptions and nc.text == ill.smiles, (ill.assumptions, nc.reason)
    else:
        assert note in ill.assumptions, ill.assumptions
        if reason == "labels":
            assert nc.labels and "swappable(" in nc.text and "@" not in nc.text.partition(" ")[0], nc.text
        else:
            assert nc.reason == reason and nc.text is None, nc.reason
    if name == "PC 16:0/18:1(9Z) | PC 18:1(9Z)/16:0":                  # drawn and written like the _ spelling
        assert nc.text == cx_of("PC 16:0_18:1(9Z)").text and ill.smiles == both("PC 16:0_18:1(9Z)")[1].smiles
    if name == "PC 18:0;12OH/18:0":                                    # the OH chain where the name puts it: the other spelling is another string
        assert nc.text != cx_of("PC 18:0/18:0;12OH").text


def test_glycerol_c2_keeps_its_configuration_only_where_the_two_sides_can_differ():
    assert "@" not in cx_of("TG 16:0/18:1/16:0").text                       # sn-1 = sn-3 whatever the sn-2 runs are
    assert "@" in cx_of("TG 18:1/16:0/20:1").text                           # same atoms, other run totals: 18:1 at sn-1, 20:1 at sn-3
    assert "@" in cx_of("TG 18:1(9Z)/16:0/18:1").text                       # sn-1 9Z given, sn-3 open
    assert "@" in cx_of("TG 18:1(9)/16:0/18:1(9)").text                     # both geometries open: sn-1 9E, sn-3 9Z is one expansion
    for name in ("TG 18:1(9Z)/16:0/18:1", "TG 18:1/16:0/20:1", "TG 18:1/16:0/18:1", "TG 18:1(9)/16:0/18:1(9)"):
        assert same_molecule_open_stereo(expand_default(name), both(name)[1].mol), name
    nc = cx_of("TG 18:1/16:0/20:1")                            # the kept tag is the one the / order gives: flipped, it is the other molecule
    flipped = nc.text.replace("[C@H]", "[X]").replace("[C@@H]", "[C@H]").replace("[X]", "[C@@H]")
    assert flipped != nc.text and not same_molecule_open_stereo(expand(flipped, nc.runs, nc.picks), both("TG 18:1/16:0/20:1")[1].mol)


def _identical_chain_grid():
    """TG / CL / DG / PC names whose chains are all the same, or (TG) the same at sn-1 and sn-3, carrying an open OH / OOH / oxo or no group,
    on chains with open C=C positions (runs), C=C positions without geometry, or a given geometry; with _ and with /."""
    cores = ["16:0", "18:1", "18:1(9)", "18:1(9Z)", "20:4", "20:4(5,8,11,14)"]
    out = []
    for cls, k in (("TG", 3), ("CL", 4), ("DG", 2), ("PC", 2)):
        for core in cores:
            for group in (";OH", ";OOH", ";oxo", ""):               # LIPID+: the oxo counts in DB (18:1;oxo has no C=C)
                chain = core + group
                for sep in "_/":
                    out.append("%s %s" % (cls, sep.join([chain] * k)))
                if cls == "TG":
                    out += ["TG %s/16:0/%s" % (chain, chain), "TG %s/%s/%s" % (core, chain, core), "TG %s/18:0/%s" % (chain, core),
                            "TG %s_16:0_%s" % (chain, chain)]
    return [n for n in dict.fromkeys(out) if normalize(n)["status"] == "ok"]


def test_identical_chains_with_open_groups_give_a_string_or_a_reason_never_an_exception():
    """The glycerol C2 of TG whose sn-1 and sn-3 chains are written the same used to raise when they carry an open group (the written SMILES
    lost the C2 configuration). Every name of the grid gives a string or a reason from the fixed set (build_from_name lets errors through);
    every string reads in RDKit and its default expansion is the drawing."""
    names = _identical_chain_grid()
    assert len(names) > 200
    for name in names:
        r, ill, nc = both(name)
        assert (nc.text is None) != (nc.reason is None), name
        assert nc.text or nc.reason in texts.CX_REASON_TEXT, (name, nc.reason)
        if nc.text:
            assert Chem.MolFromSmiles(nc.text) is not None, (name, nc.text)
            mol = expand_default(name)
            assert ls.drawn_elements(mol) == ls.expected_elements(r), name
            assert same_molecule_open_stereo(mol, ill.mol), (name, nc.text, ill.smiles)
    for name in ("TG 16:0;OH/18:0/16:0;OH", "TG 16:0;OH_16:0;OH_16:0;OH", "TG 18:1;OH_18:1;OH_18:1;OH", "TG 16:0;OOH_16:0;OOH_16:0;OOH",
                 "TG 18:1(9);OH_18:1(9);OH_18:1(9);OH"):
        assert cx_of(name).text, (name, cx_of(name).reason)


def test_glycerol_c2_set_only_by_where_open_groups_land_is_not_written():
    """sn-1 and sn-3 written the same and only the open groups (m:) could make them differ: swapping where the two groups land mirrors C2,
    so the configuration adds nothing and is left out. Runs and C=C with no geometry on the two sides keep it, as without the groups."""
    for name in ("TG 16:0;OH/18:0/16:0;OH", "TG 16:0;OH_16:0;OH_16:0;OH", "TG 16:0;OOH_16:0;OOH_16:0;OOH", "TG 18:1;oxo/18:0/18:1;oxo"):
        smiles, cx = parse_cx(cx_of(name).text)
        assert "@" not in smiles and len(cx["m"]) == name.count(";") and not cx["labels"], (name, smiles)
    for name in ("TG 18:1;OH_18:1;OH_18:1;OH", "TG 18:1(9);OH_18:1(9);OH_18:1(9);OH", "TG 18:1(9)/16:0;OH/18:1(9)"):
        smiles, cx = parse_cx(cx_of(name).text)
        assert "@" in smiles and cx["m"], (name, smiles)


def test_a_c2_the_writer_would_drop_with_star_components_is_kept_when_the_sides_differ():
    """TG 18:1;OH/16:0/20:1: the two sides are the same atoms (runs) with other totals, so the / order lives in the C2 configuration. RDKit
    2024.09 drops it when it writes a SMILES with * components; the components are then written one by one. Flipped, it is the other molecule."""
    name = "TG 18:1;OH/16:0/20:1"
    nc = cx_of(name)
    assert "@" in nc.text and nc.text.startswith("*O.") and len(nc.constrains) == 2
    drawn = both(name)[1].mol
    assert same_molecule_open_stereo(expand_default(name), drawn)
    flipped = nc.text.replace("[C@H]", "[X]").replace("[C@@H]", "[C@H]").replace("[X]", "[C@@H]")
    assert not same_molecule_open_stereo(expand(flipped, nc.runs, nc.picks), drawn)


def test_a_stray_c2_mark_is_caught():
    with pytest.raises(AssertionError):                           # TG 16:0/16:0/16:0 with a tag on glycerol C2, which is no stereocentre
        _open_cc_centres("CCCCCCCCCCCCCCCC(=O)OC[C@H](COC(=O)CCCCCCCCCCCCCCC)OC(=O)CCCCCCCCCCCCCCC")
    assert _without_tags("CC=CCC(=O)OC[C@H](COC(=O)CC=CC)OC(=O)C", {8}) == "CC=CCC(=O)OCC(COC(=O)CC=CC)OC(=O)C"


def test_c2_kept_for_open_cc_geometry_is_the_one_the_name_gives():
    """TG 18:1(9)/16:0/18:1(9): giving the two open C=C different geometries yields the drawings of TG 18:1(9E)/16:0/18:1(9Z) and of
    TG 18:1(9Z)/16:0/18:1(9E), glycerol C2 configured; the string has no block and RDKit drops the tag on reading it as it is."""
    text = cx_of("TG 18:1(9)/16:0/18:1(9)").text
    assert "|" not in text and text.count("C=C") == 2 and "/" not in text and "\\" not in text
    e, z = "/C=C/", "/C=C\\"
    a, b, c = text.split("C=C")
    first_e, first_z = a + e + b + z + c, a + z + b + e + c
    want = {ls.illustrate(n).smiles for n in ("TG 18:1(9E)/16:0/18:1(9Z)", "TG 18:1(9Z)/16:0/18:1(9E)")}
    assert {canon(first_e), canon(first_z)} == want and all("@" in s for s in want)
    assert "@" not in canon(text) and _open_cc_centres(text)


def test_pc_with_open_sn_order_and_open_cc_position():
    nc = cx_of("PC 16:0_18:1")
    smiles, cx = parse_cx(nc.text)
    assert sorted(cx["labels"].values()) == ["sn1", "sn2"] and cx["swappable"] == ["sn1", "sn2"]
    assert len(cx["sg"]) == 2 and cx["constrain"] == [(["a", "b"], 14)] and not cx["m"]
    assert nc.text.endswith(" constrain(a+b=14) swappable(sn1,sn2)")
    assert "@" not in smiles                                   # glycerol C2: no configuration when the sn order is open
    assert "/" not in smiles and "\\" not in smiles            # the C=C has no geometry


def test_the_sum_composition_has_no_name_version():
    assert cx_of("PC 34:1").reason == "species"
    o = run_lipid_short_name({"name": "PC 34:1"})["outputs"]["cxsmiles"]
    assert o["order"] == ["Illustrative", "From the name"] and list(o["formats"]) == ["Illustrative"]
    assert o["reasons"] == {"From the name": texts.CX_REASON_TEXT["species"]}


def test_fa_20_4_has_five_runs_and_the_carbon_arithmetic_holds():
    nc = cx_of("FA 20:4")
    smiles, cx = parse_cx(nc.text)
    assert len(cx["sg"]) == 5 and cx["constrain"] == [(["a", "b", "c", "d", "e"], 10)]
    mol = Chem.MolFromSmiles(smiles)
    sp2 = sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "C" and a.GetHybridization() == Chem.HybridizationType.SP2) - 1      # minus C1 (C=O)
    assert sp2 == 8 and 20 == 1 + sp2 + 1 + 10                   # C1 + 8 sp2 + CH3 + 10 CH2 in the runs
    assert nc.runs == {"a": 4, "b": 1, "c": 1, "d": 1, "e": 3}  # the drawing: 5Z,8Z,11Z,14Z (written from the methyl end: a is the last run)


def test_an_open_oh_position_is_an_m_bond():
    nc = cx_of("FA 18:1;OH")
    smiles, cx = parse_cx(nc.text)
    assert smiles.startswith("*O.") and len(cx["m"]) == 1 and len(cx["sg"]) == 2
    mol = Chem.MolFromSmiles(smiles)
    (dummy, cands), = cx["m"]
    run_atoms = {a for a, _ in cx["sg"]}
    ch3 = [c for c in cands if mol.GetAtomWithIdx(c).GetTotalNumHs() == 3]
    assert set(cands) == run_atoms | set(ch3) and len(ch3) == 1      # the runs and the ω carbon, never an sp2 carbon
    assert "*=O" in cx_of("FA 18:1;oxo").text and "*OO" in cx_of("FA 18:1;OOH").text


def test_an_oxo_goes_only_on_ch2():
    smiles, cx = parse_cx(cx_of("FA 18:1;oxo").text)           # LIPID+: 18:1;oxo has 0 C=C, the DB is the C=O
    mol = Chem.MolFromSmiles(smiles)
    (_, cands), = cx["m"]
    assert len(cands) == 16 and all(mol.GetAtomWithIdx(c).GetTotalNumHs() == 2 for c in cands)


def test_ceramide_base_runs_start_after_c3_and_have_no_stereo():
    nc = cx_of("Cer 18:1;O2/16:0")
    smiles, cx = parse_cx(nc.text)
    assert "@" not in smiles and cx["constrain"] == [(["a", "b"], 12)]          # 18 = C1-C3 (template) + 2 sp2 + CH3 + 12
    assert nc.runs == {"a": 12, "b": 0}                         # written from the methyl end: b is the run from C4, 0 long for the drawn Δ4
    mol = expand_default("Cer 18:1;O2/16:0")
    assert same_molecule_open_stereo(mol, both("Cer 18:1;O2/16:0")[1].mol)
    assert Chem.MolToSmiles(mol) == Chem.MolToSmiles(Chem.MolFromSmiles("CCCCCCCCCCCCCC=CC(O)C(CO)NC(=O)CCCCCCCCCCCCCCC"))   # Δ4 at run length 0
    t = parse_cx(cx_of("Cer t18:0/16:0").text)[1]
    assert len(t["m"]) == 1 and len(t["m"][0][1]) == 15                         # the third OH: any base carbon from C4 to C18


def test_lyso_labels_the_free_oh_and_a_slash_fixes_the_position():
    smiles, cx = parse_cx(cx_of("LPC 18:1").text)
    mol = Chem.MolFromSmiles(smiles)
    free = [i for i in cx["labels"] if mol.GetAtomWithIdx(i).GetTotalNumHs() == 1]
    assert sorted(cx["labels"].values()) == ["sn1", "sn2"] and len(free) == 1 and cx["labels"][free[0]] == "sn2"
    smiles, cx = parse_cx(cx_of("PC 18:1/0:0").text)
    assert not cx["labels"] and ("[C@@H]" in smiles or "[C@H]" in smiles)
    assert cx_of("LPC 0:0/18:1").reason == "sn_positions"      # the drawing keeps the chain at sn-1: the given sn-2 cannot be written


def test_tg_dg_mg_label_every_glycerol_position_that_can_hold_a_chain():
    for name, labels in (("TG 16:0_18:1_18:2", ["sn1", "sn2", "sn3"]), ("DG 16:0_18:1", ["sn1", "sn2", "sn3"]), ("DG 16:0_16:0", ["sn1", "sn2", "sn3"]),
                         ("MG 18:1", ["sn1", "sn2", "sn3"]), ("MGDG 16:0_18:1", ["sn1", "sn2"])):
        _, cx = parse_cx(cx_of(name).text)
        assert sorted(cx["labels"].values()) == labels and cx["swappable"] == labels, name
    nc = cx_of("TG 16:0_18:1_18:2")
    assert len(nc.constrains) == 2 and "swappable(sn1,sn2,sn3)" in nc.text
    assert "|" not in cx_of("TG 16:0_16:0_16:0").text          # nothing to swap
    assert not parse_cx(cx_of("TG 16:0/18:1/18:2").text)[1]["labels"] and "@" in cx_of("TG 16:0/18:1/18:2").text


def test_chains_that_differ_only_in_length_are_labelled_and_swappable():
    """With open C=C positions a chain is written as one CH2 per run, so 18:1 and 20:1 have the same atoms and differ only in the
    constrain total: the sn order is still open."""
    for name, swappable in (("PC 18:1_20:1", ["sn1", "sn2"]), ("PE 18:2_20:2", ["sn1", "sn2"]), ("MGDG 18:1_20:1", ["sn1", "sn2"]),
                            ("TG 16:1_18:1_20:1", ["sn1", "sn2", "sn3"]), ("CL 18:1_18:1_20:1_16:1", ["sn1", "sn2", "sn1'", "sn2'"])):
        nc = cx_of(name)
        _, cx = parse_cx(nc.text)
        assert sorted(cx["labels"].values()) == sorted(swappable) and cx["swappable"] == swappable, name
        assert "@" not in nc.text.partition(" ")[0] or name.startswith("MGDG"), name         # glycerol C2 open (MGDG: the galactose has @)
    assert "$" not in cx_of("PC 18:1_18:1").text and "swappable" not in cx_of("PC 18:1_18:1").text      # the same chain twice: nothing to swap
    nc = cx_of("PC 18:1_20:1")
    swapped = expand(nc.text, nc.runs, nc.picks, perm={"sn1": "sn2", "sn2": "sn1"})
    assert same_molecule_open_stereo(swapped, ls.illustrate("PC 20:1/18:1").mol)       # the other sn order is in the string


def test_an_open_sn_order_is_labelled_whenever_the_chains_are_not_all_the_same():
    """Every generated name with an open sn order: the positions that can swap (ether chains stay at sn-1; DG's free OH counts) carry
    $snN$ labels and swappable(...) exactly when what sits on them is not all the same; expanding the default choice gives the drawing."""
    labelled = 0
    for name in (n for n in GENERATED if "/" not in n):
        r, ill, nc = both(name)
        assert nc.text, (name, nc.reason)
        cls, chains = name.split(" ", 1)
        chains = chains.split("_")
        things = [c for c in chains if not c.startswith(("O-", "P-"))] + ["H"] * (SN_SITES[cls] - len(chains))
        _, cx = parse_cx(nc.text)
        want = len(things) > 1 and len(set(things)) > 1
        assert bool(cx["labels"]) == want and bool(cx["swappable"]) == want, (name, nc.text)
        if want:
            assert len(cx["swappable"]) == len(things), (name, nc.text)
            labelled += 1
        else:                                                   # nothing to label: the arrangement is given, glycerol C2 as drawn
            assert _centres(expand_default(name)) == _centres(Chem.MolFromSmiles(ill.smiles)), (name, nc.text, ill.smiles)
        assert same_molecule_open_stereo(expand_default(name), ill.mol), (name, nc.text, ill.smiles)
    assert labelled > len(GENERATED) // 3


def _centres(mol):
    return sum(1 for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED)


def test_cardiolipin_has_four_swappable_positions():
    smiles, cx = parse_cx(cx_of("CL 18:2_18:2_18:1_18:0").text)
    assert sorted(cx["labels"].values()) == ["sn1", "sn1'", "sn2", "sn2'"] and cx["swappable"] == ["sn1", "sn2", "sn1'", "sn2'"]
    assert "@" not in smiles
    same = cx_of("CL 18:0_18:0_18:0_18:0").text                 # nothing to swap: both glycerol C2 as drawn
    assert same == both("CL 18:0_18:0_18:0_18:0")[1].smiles and same.count("@") >= 2 and "|" not in same
    _, cx = parse_cx(cx_of("MLCL 18:2_18:2_18:2").text)        # three chains and a free OH on four positions
    assert sorted(cx["labels"].values()) == ["sn1", "sn1'", "sn2", "sn2'"]


def test_cardiolipin_slash_order_is_written_only_when_each_glycerol_has_one_kind_of_chain():
    """Chains 1, 2 sit on one glycerol and 3, 4 on the other; which of a glycerol's two chains is at sn-1 is a convention the name does
    not settle, so a / order is written only when each glycerol carries the same chain twice (written positions included)."""
    for name in ("CL 16:0/16:0/18:1(11Z)/18:1(11Z)", "CL 18:2/18:2/18:2/18:2", "CL 16:0/16:0/18:1/18:1"):
        nc = cx_of(name)
        assert nc.text and not nc.labels and "@" in nc.text, (name, nc.reason)
        assert same_molecule_open_stereo(expand_default(name), both(name)[1].mol), name
    assert cx_of("CL 16:0/16:0/18:1(11Z)/18:1(11Z)").text == both("CL 16:0/16:0/18:1(11Z)/18:1(11Z)")[1].smiles
    for name in ("CL 18:2/18:2/18:1/18:0", "CL 16:0/18:1/18:2/18:2", "CL 16:0/16:0/18:1/18:2", "CL 18:1(9Z)/18:1(11Z)/18:2/18:2",
                 "CL 16:0/18:1/16:0/18:1"):
        assert cx_of(name).reason == "sn_positions", name


def test_ether_chains_stay_at_sn1():
    text = cx_of("PE O-16:0_18:0").text                        # one position left after the ether chain: the sn arrangement is given
    assert "|" not in text and "@" in text and text == both("PE O-16:0_18:0")[1].smiles
    _, cx = parse_cx(cx_of("TG O-16:0_18:0_16:0").text)
    assert cx["swappable"] == ["sn2", "sn3"]
    text = cx_of("PE P-18:0/20:4").text
    assert "/C=C\\" in text and "@" in text and "constrain(a+b+c+d+e=10)" in text and "$" not in text
    nc = cx_of("PE P-18:1_20:4")                                # vinyl C1=C2 fixed (1Z), the other C=C in runs after it
    assert "O/C=C\\" in nc.text and (["f", "g"], 13) in nc.constrains


def test_a_forced_sn_arrangement_keeps_the_drawn_glycerol_c2():
    """A glycerolipid class name is the natural sn-glycerol; with _ only the chain order is open. When nothing can swap (the same chain on
    every position that can, or one position left once the ether chain is at sn-1) the arrangement is given and glycerol C2 is as drawn."""
    for name in ("LPE-O 18:1(9Z)", "LPC-P 16:0", "PC O-16:0_18:1(9Z)", "PE P-18:0_20:4(5Z,8Z,11Z,14Z)", "PC 16:0_16:0", "MG O-16:0",
                 "TG O-16:0_18:0_18:0", "CL 16:0_16:0_16:0_16:0"):
        r, ill, nc = both(name)
        assert not ill.assumptions and nc.text == ill.smiles and "@" in nc.text and not nc.labels, (name, nc.text, ill.smiles)
    text = cx_of("PC 18:1_18:1").text                          # the same open chain twice: nothing to label, C2 configured, runs stay open
    assert "$" not in text and "@" in text and "Sg:n" in text
    assert "@" in cx_of("TG O-16:0_18:1_18:1").text and "$" not in cx_of("TG O-16:0_18:1_18:1").text


def test_open_positions_still_get_labels_and_an_unconfigured_c2():
    """DG / MG (a free OH can sit on any glycerol position) and lyso acyl names: labels, swappable, glycerol C2 not configured."""
    for name, labels in (("DG 16:0_16:0", 3), ("DG 18:1(9Z)_18:1(9Z)", 3), ("DG 16:0_18:1", 3), ("MG 16:0", 3), ("MG 18:1(9Z)", 3),
                         ("LPC 16:0", 2), ("LPC 18:1(9Z)", 2), ("LPE 18:0", 2), ("PC 16:0_18:1(9Z)", 2), ("TG 16:0_18:1(9Z)_16:0", 3)):
        smiles, cx = parse_cx(cx_of(name).text)
        assert len(cx["labels"]) == len(cx["swappable"]) == labels and "@" not in smiles, (name, smiles)


def test_class_level_ether_written_when_the_name_fixes_the_ether_chain():
    """Ether only in the class name (PE-O, PE-P, TG-O): the chain that is the ether chain is given when the chains that can be it are the
    same (written positions included) or when / puts the first of them at sn-1. Then the string is the drawing."""
    for name in ("PE-O 18:1(11Z)/18:1(9Z)", "PE-P 18:1(11Z)/18:1(9Z)", "PC-O 18:1(11Z)/18:1(9Z)", "PE-O 18:1(9Z)/18:1(9Z)", "PE-O 18:0/18:0",
                 "TG-O 16:0/16:0/16:0", "PC-O 16:0/16:0", "PE-P 18:0_18:0", "PE-O 18:0_18:0", "PE-O 18:1(9Z)_18:1(9Z)", "TG-O 16:0_16:0_16:0"):
        r, ill, nc = both(name)
        assert set(r["flags"]) & {"ether_chain_unknown", "p_landing_ambiguous"} and not ill.assumptions, name
        assert nc.text == ill.smiles, (name, nc.reason, nc.text, ill.smiles)
    assert cx_of("PE-O 18:1(9Z)/18:1(9Z)").text == cx_of("PE O-18:1(9Z)/18:1(9Z)").text          # the same as the chain-marked spelling
    assert cx_of("PE-O 18:1(11Z)/18:1(9Z)").text == cx_of("PE O-18:1(11Z)/18:1(9Z)").text
    nc = cx_of("PE-P 18:1_18:1")                                # same chains, open positions: the P- chain is one of two equal chains
    assert nc.text and ("O/C=C\\" in nc.text or "/C=C\\O" in nc.text) and not nc.labels      # the vinyl ether, 1Z
    # the drawing picked the ether chain and says so (O-: the most saturated one; P- with two named chains: split from the total)
    for name in ("PE-O 20:4/18:0", "PE-O 16:0/18:1(9Z)", "TG-O 16:0/18:1(9Z)/16:0", "PE-P 18:0/20:4"):
        assert cx_of(name).reason == "chain_role" and any(a.startswith("Ether chain assumed") for a in both(name)[1].assumptions), name
    # the chains that can be the ether chain differ only in written positions and _ does not say which is at sn-1: the drawing leaves those
    # positions out (the chains are then the same) and says so; the name version gives the same reason
    for name in ("PE-O 18:1(11Z)_18:1(9Z)", "PE-P 18:1(11Z)_18:1(9Z)", "PC-P 18:1_18:1(11Z)", "TG-O 18:1_18:1(9Z)_18:1"):
        notes = both(name)[1].assumptions
        assert cx_of(name).reason == "positions" and any(a.startswith(ls.POSITIONS_NOT_USED_FOR) for a in notes), (name, cx_of(name).reason)
        assert not any(a.startswith(cxsmiles._ROLE_NOTES) for a in notes), name


def test_given_positions_are_written_and_missing_geometry_stays_open():
    smiles, cx = parse_cx(cx_of("PC 16:0_18:2(9Z,12Z)").text)
    assert not cx["sg"] and sorted(cx["labels"].values()) == ["sn1", "sn2"] and smiles.count("/C=C\\") == 2
    smiles, _ = parse_cx(cx_of("FA 18:2(9Z,12)").text)
    mol = Chem.MolFromSmiles(smiles)
    stereo = [b.GetStereo() for b in mol.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE and b.GetBeginAtom().GetSymbol() == "C"
              and b.GetEndAtom().GetSymbol() == "C"]
    assert sorted(map(str, stereo)) == ["STEREONONE", "STEREOZ"]
    nc = cx_of("Cer d18:1/16:0;(2OH)")                          # the given 2-OH is written in place
    assert not parse_cx(nc.text)[1]["m"] and "C(=O)C(O)" in Chem.MolToSmiles(expand_default("Cer d18:1/16:0;(2OH)"))
    assert cx_of("FAHFA 16:0/18:0;12OH").text and not parse_cx(cx_of("FAHFA 16:0/18:0;12OH").text)[1]["m"]


def test_fahfa_with_an_open_ester_position_is_an_m_bond_from_the_acyloxy_group():
    smiles, cx = parse_cx(cx_of("FAHFA 16:0/18:1;OH").text)
    assert smiles.startswith("*OC(=O)CCCCCCCCCCCCCCC.") and len(cx["m"]) == 1
    smiles, cx = parse_cx(cx_of("FAHFA 16:0/18:0;OH").text)
    assert smiles.startswith("*OC(=O)CCCCCCCCCCCCCCC.") and len(cx["m"]) == 1 and len(cx["m"][0][1]) == 17     # any of C2-C18


def test_fahfa_with_two_identical_chains_written_with_underscore_has_a_name_version():
    """With _ the name does not say which chain is the hydroxy fatty acid; when the two chains are the same it does not matter (the same
    molecule either way), so the string is the one of the / spelling. Chains that differ only in written positions: the drawing leaves
    those positions out and draws two identical chains (positions). Other different chains: the drawing picked one (chain_role)."""
    for name in ("FAHFA 16:0_16:0", "FAHFA 18:1_18:1", "FAHFA 18:1(9Z)_18:1(9Z)"):
        r, ill, nc = both(name)
        assert "hfa_chain_unknown" in r["flags"] and nc.text, (name, nc.reason)
        assert nc.text == cx_of(name.replace("_", "/")).text and parse_cx(nc.text)[1]["m"], name
        assert same_molecule_open_stereo(expand_default(name), ill.mol), name
    assert cx_of("FAHFA 16:0_18:0").reason == "chain_role"
    for name in ("FAHFA 18:1(9Z)_18:1(11Z)", "FAHFA 18:1_18:1(9Z)", "FAHFA 18:1(9Z)_18:1(9E)"):
        r, ill, nc = both(name)
        assert nc.reason == "positions" and ill.smiles == both("FAHFA 18:1_18:1")[1].smiles, (name, nc.reason)


def test_fahfa_with_more_than_one_oh_does_not_say_which_one_carries_the_ester():
    """(9OH,12OH) and (12OH,9OH) say the same thing; the drawing puts the ester on the first one and says so in Assumptions."""
    for name in ("FAHFA 16:0/18:0;(9OH,12OH)", "FAHFA 16:0/18:0;(12OH,9OH)", "FAHFA 16:0/18:0;(9OH,10OH)", "FAHFA 16:0/18:0;9OH;OH"):
        assert cx_of(name).reason == "ester_position" and cx_of(name).text is None, name
    one = cx_of("FAHFA 16:0/18:0;12OH").text                                # one OH, at C12: the ester is there
    assert one == both("FAHFA 16:0/18:0;12OH")[1].smiles and "|" not in one


@pytest.mark.parametrize("name, reason", [
    ("PC 34:1", "species"), ("Cer 34:1;O2", "species"), ("PE-P 38:4", "species"),
    ("PC 16:0_18:1;O2", "untyped_oxygen"), ("FA 18:1;O", "untyped_oxygen"), ("Cer 18:1;O2/16:0;O", "untyped_oxygen"), ("Cer 18:1/16:0", "untyped_oxygen"),
    ("PA-ether 18:2_18:1", "chain_role"), ("WE 16:0/18:1", "chain_role"), ("NAPE 16:0/18:1/18:2", "chain_role"), ("FAHFA 18:1_16:0", "chain_role"),
    ("PE-P 18:0_16:1", "chain_role"), ("PE-P 18:0_20:4", "chain_role"), ("PE-O 18:0_20:4", "chain_role"),       # which chain is the P- / O- chain
    ("HexCer 18:1;O2/16:0", "head_group"), ("Hex2Cer d18:1/16:0", "head_group"), ("PIP 16:0_18:1", "head_group"), ("HexDG 16:0_18:1", "head_group"),
    ("MHDG 16:0_18:1", "head_group"), ("SE 28:1/18:1", "head_group"), ("IPC 18:0;O3/26:0", "head_group"), ("MIPC 18:0;O3/26:0", "head_group"),
    ("DG-HexA 16:0_18:1", "head_group"), ("DHDG 16:0_18:1", "head_group"), ("MG-Hex 16:0", "head_group"), ("HexCer-NS d18:1/16:0", "head_group"),
    ("GalCer d18:1/16:0", "sugar_template"), ("GalCer-d(18:1/16:0)", "sugar_template"), ("LacCer d18:1/16:0", "sugar_template"),
    ("FAHFA 16:0/18:0;(9OH,12OH)", "ester_position"),
    ("SHexCer d18:1/16:0", "head_group"), ("GM3 d18:1/16:0", "head_group"),
    ("ST 24:1;O4;Phe", "untyped_oxygen"), ("ST-Phe 24:1;OH3;COOH", "head_group"), ("Cer-Hex4-HexNAc2-Fuc-NeuAc 34:1;O2", "no_template"),
    ("FA 18:1(20Z)", "positions"),
    ("PC 0:0/18:1", "sn_positions"), ("DG 16:0/0:0/18:1", "sn_positions"), ("BMP 18:1_18:1", "sn_positions"),
    ("FA 18:1;9OH", "group_on_open_chain"),
    ("FA 18:1;Ep", "group_open"), ("FA 18:2;COOH", "group_open"),
    ("FA 17:0(15Me)", "branched"), ("FA iso-17:0", "branched"),
    ("ST 27:1;O", "untyped_oxygen"), ("FA 4:3", "no_structure"),
])
def test_names_without_a_name_version_say_why(name, reason):
    assert cx_of(name).reason == reason and cx_of(name).text is None


@pytest.mark.parametrize("name", ["MGDG 16:0_18:1", "DGDG 16:0_18:1", "SQDG 16:0_16:0", "GlcADG 16:0_18:1", "GlcCer d18:1/16:0", "CE 18:1",
                                  "GlcCer-d(18:1/16:0)", "GlcCer_NDS d18:0/16:0", "DGGA 16:0_18:1", "MGMG 16:0", "DGMG 16:0", "SQMG 16:0",
                                  "MGDG O-16:0_18:1", "EtherMGDG O-16:0_18:1", "EtherDGDG O-16:0_18:1", "MGDG-O 16:0_16:0", "DGDG-O 16:0_16:0",
                                  "Cer 18:1;O2/16:0;OH", "SM d18:1/16:0", "PS 16:0_18:1", "DGTS 16:0_18:1", "OxPC(16:0_18:1(Ke))+H",
                                  "CoA 16:0", "18:1(9Z)-CoA", "AMP 16:0", "CoQ10", "NAAla 16:0", "NAT 18:1",
                                  "PT 16:0_18:1", "PnC 16:0_18:1", "PnE 16:0_18:1", "CDP-DAG 16:0_18:1", "CPA 16:0", "PA-phos 16:0_18:1",
                                  "LysoSM d18:1", "SL 18:0;O/16:0", "FAHFA 18:0;9O(FA 16:0)"])
def test_class_names_that_fix_the_head_group_have_a_name_version(name):
    assert cx_of(name).text, cx_of(name).reason


def test_dgga_is_glcadg():
    """class_info: DG-HexA is "DGGA / GlcADG", the same glucuronic acid."""
    assert cx_of("DGGA 16:0/18:1(9Z)").text == cx_of("GlcADG 16:0/18:1(9Z)").text == both("DGGA 16:0/18:1(9Z)")[1].smiles
    assert cx_of("DGGA 16:0_18:1").text == cx_of("GlcADG 16:0_18:1").text


def test_the_lipidoracle_examples_come_out_in_the_same_scheme():
    """LipidOracle's two documented examples (their m: list also takes sp2 carbons; here only sp3 carbons are listed)."""
    smiles, cx = parse_cx(cx_of("PC 16:0_18:1(9)").text)
    assert cx["swappable"] == ["sn1", "sn2"] and not cx["sg"] and not cx["m"] and "@" not in smiles and "/" not in smiles
    assert Chem.MolToSmiles(Chem.MolFromSmiles(smiles)) == Chem.MolToSmiles(Chem.MolFromSmiles(
        "C(COP(=O)([O-])OCC[N+](C)(C)C)(OC(=O)CCCCCCCC=CCCCCCCCC)COC(=O)CCCCCCCCCCCCCCC"))
    smiles, cx = parse_cx(cx_of("DG 18:0/18:2(9,12);OH").text)
    (_, cands), = cx["m"]
    assert len(cands) == 13 and "[C@" in smiles                 # 18 - C1 - 4 sp2 carbons; the / order keeps the glycerol configuration


# ---------------------------------------------------------------- the page
def test_the_runner_gives_both_tabs_in_order():
    o = run_lipid_short_name({"name": "PC 16:0_18:1"})["outputs"]
    cx = o["cxsmiles"]
    assert set(cx) == {"order", "formats", "reasons"} and cx["order"] == ["Illustrative", "From the name"] and cx["reasons"] == {}
    assert cx["formats"]["Illustrative"] == ls.illustrate("PC 16:0_18:1").smiles and "|" not in cx["formats"]["Illustrative"]
    assert cx["formats"]["From the name"] == cx_of("PC 16:0_18:1").text


def test_a_name_without_a_drawing_has_no_cxsmiles_block_or_only_the_reasons_it_needs():
    for name in ("Cer-Hex4-HexNAc2-Fuc-NeuAc 34:1;O2", "FA 4:3", "FA iso-17:0"):
        assert "cxsmiles" not in run_lipid_short_name({"name": name})["outputs"], name
    assert cxsmiles_output(normalize("FA 4:3"), "FA 4:3", None, "No illustrative structure for this name.") is None


def test_the_name_version_never_breaks_the_page(monkeypatch):
    def boom(r, raw):
        raise ValueError("bug")
    monkeypatch.setattr(cxsmiles, "_write", boom)
    o = run_lipid_short_name({"name": "PC 16:0_18:1"})["outputs"]
    assert o["cxsmiles"]["reasons"] == {"From the name": texts.CX_REASON_TEXT["no_structure"]} and "Illustrative" in o["cxsmiles"]["formats"]
    assert "structure" in o


def test_the_spec_block():
    m = next(m for m in spec.MODULES if m["id"] == "lipid_short_name")
    block = next(b for b in m["outputs"] if b["id"] == "cxsmiles")
    assert block["type"] == "formats" and block["label"] == "Structure as CXSMILES" and block["title"] == "CXSMILES"
    assert len(block["help"]) == 3 and all(len(h) <= 160 for h in block["help"])
    assert [b["id"] for b in m["outputs"]].index("cxsmiles") == [b["id"] for b in m["outputs"]].index("structure") + 1
