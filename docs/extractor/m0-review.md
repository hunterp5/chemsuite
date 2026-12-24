# The tests that decide extractor's design (M0)

Measured 2026-12-23 on an M1 Mac (8 GB, CPU only). The bars were set in
[EXTRACTOR_PLAN.md](../EXTRACTOR_PLAN.md) before measuring. The scripts are `ocsr_onnx.py`,
`ocsr_marks.py` and `ocsr_tables.py` in `scripts/review`; their data and the labels made by eye are
in `samples/ocsr/` and are not committed.

| Test | Bar | Measured | |
|---|---|---|---|
| MolScribe in ONNX Runtime | same SMILES on 99.5% of 631; 1.5x the time at most | 631 of 631; 1.08x | passes |
| Detector in ONNX Runtime | 99% of boxes at IoU 0.9; license confirmed | 533 of 533, none extra, 124 pages; CC BY 4.0 | passes |
| Attachment points, held-out documents | 95% found, 2% false at most | 169 of 170 (99.4%); 3 of 252 (1.2%) | passes |
| OCR of picture tables | 98% of cells exact | whole page 300 of 307 (97.7%); cell by cell 304 (99.0%) | see below |

Neither torch nor TensorFlow is needed, and no worker in an interpreter of its own.

## MolScribe

- Three graphs: the encoder, one decoding step with its cache, and the bonds. The loop is Python.
- **It decodes every token with the position encoding of the first.** Its code never passes the step
  on, and the weights expect that. With the true positions 9 of 631 readings change. A port must keep
  this, and a test must hold it.
- Alone on the machine, over 40 images run twice each way: median 0.62 and 0.80 s with torch, 0.67
  and 0.86 s with ONNX.

## Detector

- Three graphs (backbone, boxes, masks); region proposals, pooling and suppression are numpy.
- Slower than TensorFlow: a median of 3.7 s a page against 2.5 s. Cutting out the drawings from the
  masks comes on top and was not ported or timed here.

## Attachment points

- Looking for a stroke across the end of each bond MolScribe reports found 41 of 60 on development
  documents and was dropped: the mark bends the reading itself. A small network (872 kB) that looks
  at the picture replaced it. It learns only from drawings made by the script.
- The first version flagged 28.5% of unmarked development pictures; hashed stereo bonds, letters at
  bond ends, highlights and 3D pictures were then added to the drawings. The threshold, 0.7, was
  chosen on the development documents (92 of 95 found, 3 of 130 false) before the held-out ones were
  scored, once.
- Held out: four articles (126 of 127 found, 2 of 171 false) and pictures from ten patents (43 of 43,
  1 of 81).
- Limits: many held-out marks repeat the same few fragments. 96 of 220 patent pictures, strips of
  many drawings, were too small to label by eye and are left out. A picture is counted, not each
  mark in it: whether the mark falls on the right atom is still to be tested, in M2. The labels were
  made by the same reader who wrote the training drawings.

## OCR

- RapidOCR 3.10.1 on five tables, at 300 dpi. Reading the whole page misses the bar by one cell, and
  five of its seven errors change what is read: compound 9 as 6, `<5` as `5`, and three times a `/`
  between two numbers as a 1 (`2.7 / 2.9` as `2.712.9`). The other two leave out a lone `-`.
- Reading each cell on its own got every digit right. Its three errors are a lone `-` left out. This
  was tried after seeing the first result on the same tables, so it needs new tables to confirm.
- The cells' places were given by hand. Finding them is M4's work, and is not tested here.
- **So the plan's fallback stays:** cells read from a picture start as unverified, with the picture
  beside them.

## Size and memory

- New packages: about 210 MB installed (onnxruntime 85, OpenCV 66, RapidOCR 32, pypdfium2 9).
- Models, downloaded on first use: 664 MB (reader 409, detector 255, marks 1), not reduced.
- Peak memory: detector 1.6 GB, reader 1.0 GB, OCR 0.65 GB. On an 8 GB machine they are loaded one
  after the other.
- The development environment's packages already add up to more than the 550 MB unpacked budget
  before any pruning (PySide6 349, CDPKit 197, llvmlite 126, SciPy 99). OpenCV is the part that could
  go: only RapidOCR needs it, and its models could be run directly.
