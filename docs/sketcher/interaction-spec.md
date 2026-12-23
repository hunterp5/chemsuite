# Sketcher P0: interaction spec (2026-11-05, draft)

**Decision (user, 2026-11-05):**
- ChemDraw's keys for what chemists do every day: atom labels and bond orders over the
  hovered atom or bond, and Clean Structure.
- Ketcher's keys for everything else.

Ketcher's keys below come from its source at `2b031cc2`
(`ketcher-react/src/script/ui/action/{atoms,tools,index,templates}.ts`); ChemDraw's from its
version 21 user guide.

## 1. Hover keys: act on the atom or bond under the pointer

**Decision (user, 2026-12-22): every hover key is ChemDraw 21's**, from its user guide
(PerkinElmer 2022, "Hotkeys" p. viii and pp. 57–70). The keys live in one place,
`chem/sketch/hotkeys.py`, which the keyboard and the shortcut sheet both read; they are not
repeated here. What changed from the first version:

| Key | Was (Ketcher) | Now (ChemDraw) |
|---|---|---|
| `1` `2` `3` over an atom | Single, double, triple bond | Single bond, carbonyl, phenyl |
| `=` over an atom | Charge +1 | Choose an abbreviation (`+` is the charge) |
| Shift+`n` over an atom | Na | NO2 (type `Na` as a label) |
| `4` over a bond | Aromatic | Fuse a 4-membered ring (aromatic: right-click menu) |
| `0` over a bond | Any bond | Fuse a chair (any bond: right-click menu) |

- The guide's table lists `k` twice, as K and as a sulfonyl; its list of changes says sulfonyl.
- **Our choices, where the guide is silent:** the hotspot moves to the far end of what was added;
  atoms other than carbon get a bond first; a label on an atom with several bonds, or a
  multiple one, goes on a new bond; the "longer" bond is 1.5 bonds; a group turns aside from an atom in its way
  where there is room.
- **Different from ChemDraw:** Delete erases the atom, not only its label. Dashed, bold and plain
  hashed bonds, the side of a double bond, bring to front, pi ligands and atom numbers are not in
  the model: their keys say so.
- **With nothing under the pointer** the keys pick tools as in Ketcher (`t` rings, Shift+T
  library), plus ChemDraw's `x`, Shift+`x`, `j` and Space. The decision did not cover ChemDraw's
  `t` (text) and Shift+T (brackets): both wait for K6, which adds those tools.

## 2. Commands

| Keys (Mod = Ctrl or ⌘) | Action | Source |
|---|---|---|
| `Mod+Shift+K` | Clean structure | ChemDraw. Ketcher uses this key for "copy as KET", a format we do not have. |
| `Mod+Z` / `Mod+Shift+Z`, `Mod+Y` | Undo / redo | Both |
| `Mod+X` `Mod+C` `Mod+V` | Cut, copy, paste (molfile and SMILES; molfile formats from ChemDraw, Marvin and Biovia Draw, as today's editor reads them) | Both |
| `Mod+Shift+M` | Copy as molfile | Ketcher |
| `Mod+A` / `Mod+Shift+A` | Select all / none | Ketcher |
| `Escape`, `Shift+Tab` | Select tool; Escape also cancels the current drag | Ketcher |
| `Alt+H` / `Alt+V` | Flip the selection horizontally / vertically | Ketcher |
| `Mod+G` | S-group (abbreviation, superatom) | Ketcher |
| `t` / `Shift+T` | Cycle the ring templates / open the template library | Ketcher |
| `Alt+E` | Enhanced stereo | Ketcher |

## 3. Mouse behaviour

These are re-implemented from Ketcher (`ketcher-react/src/script/editor/tool/*.ts`), each with a
test of its own.

**Bond tool**

| Action | Result | Ketcher rule |
|---|---|---|
| Click empty canvas | New bond: a single bond at −30°, other types horizontal | `bond.ts` |
| Click an atom | New bond in the largest gap. Zig-zag after one neighbour. 180° when a triple or cumulated double bond needs it. Reuses an atom that lands within 0.1 bond lengths. | `atomForNewBond` |
| Click a bond | Set it to the tool's type. With the single-bond tool, a plain bond cycles single → double → triple. Clicking a wedge or hash with the same tool flips its direction. | `bondChangingAction` (`ketcher-core/…/actions/bond.ts`) |
| Drag from an atom | Bond follows the pointer, snapping to 15° steps (Ketcher's `fracAngle`; Ctrl frees it). Releasing on an atom bonds to it. | `bond.ts` |

**Chain tool**
- Dragging draws a zig-zag chain. One bond is added per bond length dragged, and the bond count is shown while dragging. Ctrl frees the angle. (`chain.ts`)

**Ring and template tool**

| Action | Result | Ketcher rule |
|---|---|---|
| Click empty canvas | Place the template | `template.ts` |
| Click an atom | Spiro attachment, or a substituent for templates with an attachment point | `template.ts` |
| Click a bond | Fuse on that bond | `closelyFusing.ts`, `aromaticFusing.ts` |
| Drag | Rotate before placing | `template.ts` |

**Atom tool**
- Click an atom: set its element.
- Click empty canvas: a lone atom.
- Double-click an atom: edit its label as text (element, abbreviation such as `CO2Me`,
  isotope, charge).

**Select tool**
- Rectangle or lasso selection; click a fragment to take all of it.
- Dragging the selection merges atoms that land on other atoms (`atomMerge.ts`).
- Rotate handle.

**Hover**
- The atom or bond under the pointer is highlighted.
- A bad valence (§`valence-review.md`) is marked with the reason in a tooltip.

## 4. Open items

1. ~~**ChemDraw keys.**~~ Settled 2026-12-22 from the ChemDraw 21 user guide (§1).
2. ~~**Angle-snap step.**~~ Settled in P1: 15° (`FRAC = Math.PI / 12` in
   `ketcher-core/src/application/editor/shared/utils.ts`).
3. ~~**Which ChemDraw abbreviation hotkeys to add.**~~ All thirteen (§1).
