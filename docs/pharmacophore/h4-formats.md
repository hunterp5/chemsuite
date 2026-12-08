# H4 step 0: what a `.ph4` and a `.pml` actually contain

Researched 2026-12-08, for phase H4 of [../PHARMACOPHORE_PLAN.md](../PHARMACOPHORE_PLAN.md).
Neither vendor publishes a specification. Everything here was read from real files, from the
source of readers and writers that are not the vendors', and from Schrödinger's own public
listing of its read-only MOE converter. **Nothing was tested in MOE, Phase or LigandScout**, and
the user guide says so.

Every claim carries its evidence:

- **[P]** primary: a real file, or a reader's or writer's own source;
- **[S]** second-hand: a third-party description;
- **[G]** our inference, stated as one;
- **[PH]** seen only in Pharmit, whose licence is unsettled — design reference, never a fixture.

Licence care, from `CLAUDE.md`: Schrödinger's `phase_convert_MOE` is All Rights Reserved, so its
*behavior* is described and no code is copied; pmapper is BSD-3 and freely citable; CDPKit is
LGPL-2.1 and is a comparator in `scripts/review/` only, never in the app; Pharmit's files are not
used as fixtures. Our readers and writers are clean-room from the facts below.

---

## 1. MOE `.ph4`

### The shape of a file

```
#moe:ph4que 2014.09
#pharmacophore 7 tag t value *
scheme t Unified matchsize i 0 use_Hs i 1 abspos i 0 title t $ useRval i 0 comment s $
#feature 3 expr tt color ix x r y r z r r r ebits ix gbits ix m ix
Acc df2f2 3.877 7.014 1.448 0.3 0 400 a64cff
Acc df2f2 7.220 11.077 5.625 0.3 0 400 a64cff
Don f20df2 4.778 8.432 7.805 0.3 0 400 a64cff
#endpharmacophore
```

- **Line 1** is `#moe:ph4que <year>.<month>` [P]. Versions seen in the wild: 2004.02, 2014.09,
  2022.02. Every reader read skips the line without checking the version [P].
- **Line 2** is `#pharmacophore N tag t value *` [P]. `N` equals the number of `tag type value`
  triples on the scheme line that follows — 7 in the 2014/2022 dialect, 4 in 2004 [G, from the
  examples]. No reader checks it.
- **The scheme line** has no `#`: it is a run of `tag type value` triples [P]. The 2014 dialect
  is `scheme t Unified`, `matchsize i 0`, `use_Hs i 1`, `abspos i 0`, `title t $`, `useRval i 0`,
  `comment s $`; 2004 is `scheme t PCH matchsize i 8 title t <name> comment s $`. `$` stands for
  an empty string [P for the token, G for the meaning]. **A title with a space in it has never
  been seen and would break the triples**, so we write one word [G].
  **The plan's guess that `scheme`, `matchsize` and `title` were `#` lines was wrong.**
- **`#feature N <name type> …`** [P]: the record count, then alternating column name and type
  code. Type codes are `tt`/`t` string, `r` float, `i` int, `ix` hex int; Phase logs an error for
  any other code and gives up [P]. The 2004 columns are
  `expr tt color ix x r y r z r r r ebits ix gbits ix` (8 columns); 2014 and later add `m ix`
  (9 columns) [P]. **No source shows a `tag`, `essential` or `disabled` column, or any other**
  — the plan's hope of an `essential` flag does not exist.
- **The records are a flat token stream, not lines** [P]: real MOE output hard-wraps mid-record,
  and so does its scheme line. A reader must tokenize across newlines; a writer is free to put
  one record per line, which every reader accepts [P]. One reader crashes on a blank line, so
  write none [P].
- **Which columns are mandatory:** Phase reads `expr`, `x`, `y`, `z` and `r` **by name**;
  Pharmit finds `x` and `r` by name and then counts [PH]; two other readers use fixed offsets
  with `expr` first and `x y z r` at offsets 2–5 [P]. Writing the column order above satisfies
  all four.
- `color` is a hex int without zero padding (`Don f20df2`, `Acc df2f2`, `Aro ff8000` in 2014 and
  `df20d` in 2004, `Hyd 66106`) [P]. `ebits` (0 or 1), `gbits` (300 or 400) and `m` (`a64cff`)
  are **unexplained**; we write the values observed [P for the values, G for writing them].
- **`expr`** is a feature type: `Acc`, `Don`, `Hyd`, `Aro`, `Cat`, `Ani`, and also `Don2`,
  `Acc2`, `PiN`, `PiR`, `HydA`, `Any`, `CN2`, `O2`, `ML`, `ML2` [P]. Real MOE writes `|`-joined
  sets (`Acc|Aro`) [P], **but Phase splits on the first token and only warns about the rest**
  [P], so **one record per type is the only safe output**.
- **`#volumesphere` is unverified.** No real MOE file carrying one was found. Two readers agree
  on a count followed by `x y z r` per sphere [P for the readers, G for MOE]; one writer emits a
  header `#volumesphere N x r y r z r r r` but hard-codes its count at 90 whatever it writes, so
  it establishes nothing [P]. Phase does not read volumes at all [P]. We write
  `#volumesphere N x r y r z r r r` and N rows of four numbers, and the user guide says this
  block is written on best evidence only.
- **`#constraint` has no grammar in any source** [P, absence]. We neither write nor read it; a
  `#constraint` line on the way in is skipped.
- `#endpharmacophore` ends the file and stops Phase's read [P].

### What Phase does with it (`phase_convert_MOE`, behavior only)

The plan's mapping is confirmed, with three additions and one correction [P]:

| `.ph4` `expr` | Phase |
|---|---|
| `Don` → D, `Acc` → A, `Cat` → P, `Ani` → N | as the plan said |
| `Hyd`, `HydA` → H; `Aro`, `PiR` → R | as the plan said |
| **`CN2` → P, `O2` → N** | new |
| `Any` → H, allowed to be any type | new detail |
| `Don2`, `Acc2`, `PiN` → a **projected point** on the preceding D, A or R | the parent must be the row **immediately before** |
| `ML`, `ML2` | no mapping: dropped **with a warning**, not silently |

Two behaviors that change what we write [P]:

1. **An `Aro` with no projected point becomes a hydrophobe, with a warning.** A ring survives as
   a ring only if a `PiN` row follows it. Given one `PiN`, Phase makes the opposite normal by
   reflecting through the ring center.
2. A projected row attaches to the row before it only when that row's Phase type matches;
   otherwise it becomes a projected-only site.

Phase refuses a file with no compatible site at all ("No compatible sites for Phase hypothesis"),
and needs `#feature` with the five named columns [P].

### How we write it

- The 2014.09 dialect exactly as above, one record per line, nine columns.
- `scheme t Unified`, and **`matchsize i <required>`** — `Hypothesis.required`, or 0 for "all of
  them". The 2004 example's `matchsize i 8` beside nine features is what suggests this is the
  partial-match count [G, our inference; it is the only field in either format that could carry
  it].
- `title t <the hypothesis's name, whitespace to underscores>`, or `$` when it is empty.
- **One record per type**, never a `|`-joined expr, so Phase keeps it.
- **A direction becomes a projected row right after its parent**: `Acc`→`Acc2`, `Don`→`Don2`,
  `Aro`→`PiN`, placed one Å along the direction (`PROJECTION`, our own number [G]). A feature
  whose direction is switched off (`Feature.directed` is False) writes no projected row.
- **`XB` (halogen bond) is dropped**, with a note: MOE's `expr` has no halogen type, and calling
  it a hydrophobe would be a lie. **`ML` is written as `ML`** even though Phase warns and drops
  it, because MOE itself keeps it.
- Lost on the way out, in both formats unless said otherwise: a feature's **cone half-angle**,
  its **weight**, its **optional** flag, its **label** and its **origin**. The user guide says so.

---

## 2. LigandScout `.pml`

### The shape of a native file

Real LigandScout exports (read from CDPKit's test data, LGPL-2.1 — facts only, no file is
copied or shipped) nest the pharmacophore four deep [P]:

```
<ElementContainer activeResult="-1"><ContainerPharmacophores>
<alignmentElement name="…" id="alignmentElement0" flagCode="111000000">
<pharmacophore name="…" id="pharmacophore0" pharmacophoreType="LIGAND_SCOUT">
  <point name="H" featureId="1" optional="false" disabled="false" weight="1.000000" id="feature0">
    <position x3="30.643124" y3="10.207980" z3="24.658338" tolerance="1.500000"/>
  </point>
  <plane name="AR" …><position …/><normal x3="0.688932" … tolerance="0.450000"/></plane>
  <vector name="HBD" … pointsToLigand="false" hasSyntheticProjectedPoint="false" …>
    <origin …/><target …/>
  </vector>
  <volume type="exclusion" featureId="…" optional="false" disabled="false" weight="1.0" id="feature9">
    <position …/>
  </volume>
</pharmacophore></alignmentElement></ContainerPharmacophores></ElementContainer>
```

A bare `<pharmacophore>` root is written by pmapper, PyRod and OpenPharmacophore, not by
LigandScout [P]. **The plan said the root was `pharmacophore`; that is the third-party dialect.**

- **The eight feature names** CDPKit's reader and writer know, and the only ones it accepts [P]:
  `H`, `AR`, `NI`, `PI`, `HBD`, `HBA`, and **`XBD`/`XBA` for halogen bonds** — which the plan did
  not have. **No metal feature name exists in any source** [P, absence]: not in CDPKit, pmapper
  or PyRod.
- **An exclusion is `<volume type="exclusion">`**, with no `name` [P]. pmapper writes
  `name="exclusion"` instead, which is its own quirk, and never reads volumes back [P].
- **Children** carry `x3`, `y3`, `z3` and `tolerance`: a `point` and a `volume` have `position`,
  a `plane` has `position` and `normal`, a `vector` has `origin` and `target` [P].
- **Attributes:** `name`, `featureId`, `optional`, `disabled`, `weight`, `id`, and on a vector
  `pointsToLigand` and `hasSyntheticProjectedPoint` (plus `coreCompound`/`envCompound` in
  structure-based exports) [P]. Booleans are `true`/`false`; `featureId` is an integer natively
  and a string in the Python tools, and every reader read ignores its value; `id` is
  `feature0`, `feature1`, … [P].
- **A vector's geometry** [P]: with `pointsToLigand="false"` (what CDPKit writes for donors) the
  feature sits at `origin` and `target` gives the direction; with `true` (acceptors) the feature
  sits at `target`. In the native file the far end's tolerance is 1.5× the feature's and a
  plane's normal tolerance is 0.5× [P]. Native normals are unit vectors [P].
- Numbers are `%f` with six decimals [P]; `tolerance` is the sphere's radius in Å, 1.5 Å by
  default and 0.9 Å for an aromatic plane [P].

### How we write it

- **The native `ElementContainer` wrapper** (the user's call, 2026-12-08): it is what LigandScout
  itself writes, CDPKit reads it, and Pharmit's parser searches recursively and would find it
  [P]. It costs pmapper and OpenPharmacophore, whose readers want the bare root [P]. **Our
  reader takes either root**, and tolerates pmapper's `name="exclusion"` volume.
- A directed A, D or XB becomes a `vector` (`pointsToLigand="true"` for an acceptor, `false` for
  a donor or halogen-bond donor), the far end 3 Å along the direction (`VECTOR_LENGTH`, our own
  number [G]) with 1.5× tolerance. Undirected, it is a `point`.
- A directed R becomes a `plane` with a unit `normal` at 0.5× tolerance; undirected, a `point`
  named `AR` — CDPKit's reader goes by `name`, so this is readable, though no native file does it
  [G].
- **`ML` (metal) is dropped**, with a note, because no name for it exists. So each format drops a
  different type of ours: `.ph4` loses the halogen bond, `.pml` loses the metal.
- `optional`, `disabled` and `weight` **are carried**, unlike in `.ph4`.

---

## 3. Where this leaves the plan's claims

| The plan said | Actually |
|---|---|
| `.ph4` has `#`-section markers including a scheme line | the scheme line has no `#`; it is `tag type value` triples |
| columns include `expr x y z r` | and `color`, `ebits`, `gbits`, and `m` since 2014 |
| expressions may be `\|`-joined | MOE writes them, but Phase keeps only the first type |
| `#constraint` lines are optional | no grammar for them exists anywhere; we ignore them |
| `#volumesphere` with a count and `x y z r` rows | agreed by two readers, **unverified against a real MOE file** |
| `.pml` root is `pharmacophore` | native files nest it under `ElementContainer` |
| names are HBA, HBD, H, PI, NI, AR | **and XBD, XBA**; there is no metal name |
| exclusions are `volume` elements | with `type="exclusion"`, not a `name` |
| `.pml` ↔ pmapper round trips | partly: pmapper drops volumes, ignores `normal`, and never writes a vector |
| `ML`/`ML2` are dropped by Phase | dropped **with a warning** |

**Still a guess, and written down as one:** `matchsize` as the partial-match count; the
`#volumesphere` header; `ebits`/`gbits`/`m`; our 1 Å projection and 3 Å vector length; whether
LigandScout reads a bare root; whether MOE minds a one-word title.

## 4. What can be verified without a vendor

**CDPKit's `Pharm.PharmacophoreReader` reads `.pml`**, and CDPKit is already the benchmark
comparator in `scripts/review/pharm_bench.py` (never imported by the app, which
`tests/test_architecture.py` holds). `pharm_bench.py formats` writes each sample complex's
hypothesis both ways, reads both back with our own reader, and reads the `.pml` back with
CDPKit.

**Measured 2026-12-08 (Windows, Python 3.12, CDPKit as installed for H0):**

| Complex | Ligand | Ours | By type | Exclusions | `.ph4` | `.pml` | CDPKit reads |
|---|---|---|---|---|---|---|---|
| 5GNK | 80U | 10 | A 3, D 1, H 5, XB 1 | 55 | 9 (XB dropped) | 10 | **10 + 55** |
| 3QRI | 919 | 10 | A 2, D 3, H 5 | 52 | 10 | 10 | **10 + 52** |
| 1B38 | ATP | 12 | A 2, D 5, N 2, ML 3 | 49 | 12 | 9 (3 ML dropped) | **9 + 49** |
| 4agc | AXI | 9 | A 2, D 2, H 3, R 2 | 47 | 9 | 9 | **9 + 47** |
| 6BBU | D7D | 4 | A 1, D 2, H 1 | 31 | 4 | 4 | **4 + 31** |

CDPKit read **every feature and every exclusion volume** of all five files, with its per-type
counts identical to ours — our halogen-bond donor arrived as its `HALOGEN_BOND_DONOR`, our
aromatic planes as `AROMATIC`, our charges as `NEGATIVE_IONIZABLE`/`POSITIVE_IONIZABLE`. Our own
reader likewise read back every feature each format can hold.

That is one independent parser, which is more than this plan expected to have. **It is not
LigandScout, MOE or Phase**, nothing says those three agree with CDPKit about the format, and
the user guide must not pretend otherwise.

## Sources

- Schrödinger's public Python API listing of `phase_convert_MOE` (All Rights Reserved; behavior
  read, no code copied):
  <https://learn.schrodinger.com/public/python_api/2022-1/_modules/schrodinger/application/phase/packages/phase_convert_MOE.html>
- RDKit UGM 2016, Stiefl, "RDKit Ph4 full publication" notebook, and RDKit discussion #6132
  (real 2014.09 and 2022.02 files): <https://github.com/rdkit/UGM_2016>,
  <https://github.com/rdkit/rdkit/discussions/6132>
- OpenPharmacophore (MIT): a real MOE 2004.02 file (`tests/data/pharmacophores/moe/gmp.ph4`), a
  third-party `.pml`, and its reader and writer: <https://github.com/uibcdf/OpenPharmacophore>
- CDPKit (LGPL-2.1): real LigandScout exports (`Data/Testing/1dwc_MIT_ph4.pml`,
  `1ke5678_ph4s.pml`) and `Pharm`'s `PMLFormatData.hpp`, `PMLDataReader.cpp`,
  `PMLDataWriter.cpp`: <https://github.com/molinfo-vienna/CDPKit>
- pmapper (BSD-3), `load_ls_model`/`save_ls_model`: <https://github.com/DrrDom/pmapper>
- PyRod (GPL-2.0), `pyrod_lib/write.py`: <https://github.com/wolberlab/pyrod>
- Pharmit (licence unsettled; design reference only, flagged [PH] above):
  <https://github.com/dkoes/pharmit>, <https://pharmit.csb.pitt.edu/help.html>
- Pharmer thread on an exclusion-only `.ph4`:
  <https://sourceforge.net/p/pharmer/discussion/1669176/thread/e2da07d7/>
