# Which rotation does the scan index represent?

A number rotation exp(-i phi N) multiplies the oscillator coherence |m><n| by exp(-i(m-n)phi). An ideal readout linear in that coherence can then show |m-n| cycles per number-rotation turn. This inference requires the knob to implement that generator. In Eq. 4 and Fig. 1 of the original paper the interference phase includes the phase of a final analysis pulse. The archive supplies excitation probabilities in acquisition order, with step sizes in file names. It supplies no row-by-row phase commands or conversion to an oscillator number rotation. Our angular coordinates are nominal, based on the record description. A label on a prepared state alone does not calibrate them.

The extended-prefix analysis used 165 of 177 files. Twelve were shorter than the documented nominal first sweep. For each trace we fitted amplitudes, a constant and phase offset on alternating nominal 15-degree sectors and predicted the remaining sectors. Errors below are mean absolute errors in percentage points, averaged equally over files within each row. Neither the absolute physical phase nor the amplitude was predicted from the labels.

| State | Files | One cycle | Label gap cycles | Training mean |
|---|---:|---:|---:|---:|
| 0+1 | 10 | 25.30 | 25.30 | 25.32 |
| 0+2 | 9 | 25.39 | 25.35 | 25.38 |
| 0+3 | 43 | 22.78 | 19.69 | 22.95 |
| 0+4 | 40 | 22.64 | 11.40 | 22.73 |
| 0+6 | 23 | 22.71 | 22.63 | 22.83 |
| 1+2 | 13 | 21.04 | 21.04 | 21.04 |
| 1+3 | 11 | 18.32 | 18.30 | 18.34 |
| 2+3 | 16 | 20.59 | 20.59 | 20.57 |

Among 126 traces where the predictions differ, mean error falls from 22.52 to 17.88 points with the label-gap choice. Much of the gain comes from 0+4. A post-hoc check using the FIP-105 order selector on the training sectors selected four cycles in 132/165 traces, including all ten 0+1 files and 20/23 of the 0+6 files. Thus the aggregate gain cannot identify a number rotation. Four cycles here means four per nominal indexed span. The source mentions repetition of interference measurements in some conditions; the data do not establish that repetitions explain this pattern. The paper's measured coherence contrasts and the FIP-104 intervention are separate questions.

Reproduce with phase_generator.py; phase_generator.json retains every score and exclusion. The prior eight FIP-105 held-out results also refer only to indexed sectors within files. Verify a phase-command log or a documented export convention against sample indices before interpreting any fitted cycle count as a physical winding number. [Paper](https://arxiv.org/abs/2412.09249) · [Archive](https://doi.org/10.5281/zenodo.15797402).
