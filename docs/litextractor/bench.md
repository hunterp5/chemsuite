# Reading structures from journals and patents: the bake-off

Measured 2026-12-23 on an M1 Mac (8 GB, CPU only) with `scripts/review/ocsr_bench.py` and
`scripts/review/patent_fetch.py`; the data is in `samples/ocsr/` and is not committed. *Graph*
ignores stereo, *exact* does not.

## Recognizers on single drawings

The real image sets published with MolScribe, complete molecules only. The R-group answers are few
and partly garbled, so they are not used to choose.

| set | n | MolScribe graph / exact | DECIMER 2.8.1 graph / exact |
|---|--:|--:|--:|
| ACS journals | 263 | 80.6% / 73.0% | 43.3% / 37.3% |
| USPTO patents | 148 | 95.9% / 93.9% | 62.2% / 59.5% |
| CLEF patents | 133 | 95.5% / 88.0% | 83.5% / 78.2% |

- DECIMER writes Ph as lead. Repairing that raises its ACS graph score to 51.3%, no more.
- Over all 621 graded images the two agree on 56.2%, and an agreed reading is right 97.1% of the time.
- MolScribe's confidence separates little: 95.1% right at 0.90 and above (53% of images), 90.9% at
  0.80 and above (95%).
- MolScribe takes 0.7-1.1 s an image, measured with other work running.
- Its checkpoint is a pickle. Torch's restricted loader reads it, and as safetensors it is 384 MB.

## Whole journal articles

Eight CC BY articles from NCBI's open-access bucket. DECIMER Segmentation cut out 523 pictures in
25-88 s an article. On the two pages checked by eye it missed no drawing. Its false hits are 3D
pictures, logos and rotated labels.

- **Attachment lines are lost.** In 36 random crops, all 15 fragments drawn with a wavy or dashed
  attachment became a methyl, ethyl or isopropyl group, mostly at the confidence of a right reading.
- Tables with structures are often artwork with no text layer (Table 2 of PMC13181495), so their
  values need OCR. Their structures are often vector paths, which could be read directly: not tried.

## US patents

The grants of 2026-12-08: 6,812 patents, 185 with drawn structures, 20,177 drawings. Every drawing
has a CDX and a MOL file, and the XML places it beside its text. Of the 1,839 MOL files in ten
medicinal chemistry patents, 46 did not parse cleanly.

**The MOL and CDX files can be silently wrong.** On 150 complete molecules MolScribe and the MOL
file agree on 122. Of the first 20 disagreements, looked at by eye, the MOL file had lost a label
in 18 (OMe, CF3 or Boc dropped, NH become CH2) and MolScribe was wrong in 2; 8 were not looked at.
So neither source is to be trusted alone, and agreement is the check. Both turn wavy attachment
lines into carbon, so agreement says nothing there.

The server refuses many small parallel reads. One download, filtered as it streams, works.
