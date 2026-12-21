# Stage 8: adversarial checks

Three non-biological explanations for apparent groups, and what the data says.

## A. Depth artefact

Correlation between sequencing depth and number of variants detected: **r = -0.15** (n=10).

Weak to moderate: depth alone does not explain the pattern.

## B. Batch and platform

| label     | type   |   year |   reads |   align_rate |      q30 |
|:----------|:-------|-------:|--------:|-------------:|---------:|
| anchor4a  | tumor  |   2021 | 7952474 |        97.17 | 0.946303 |
| anchor4b  | tumor  |   2021 | 7947973 |        97.74 | 0.945757 |
| anchor4c  | tumor  |   2026 | 7918530 |        91.07 | 0.975425 |
| anchor4d  | tumor  |   2026 | 7927034 |        94.13 | 0.976083 |
| mc38_2019 | cells  |   2019 | 7967245 |        99.92 | 0.955986 |
| mc38_2018 | cells  |   2018 | 7996295 |        98.3  | 0.953905 |
| mc38_2020 | cells  |   2020 | 7740779 |        95.96 | 0.931262 |
| mc38_2021 | cells  |   2021 | 7999937 |        99.1  | 0.964284 |
| mc38_2022 | cells  |   2022 | 7946957 |        98.62 | 0.943494 |
| mc38_2023 | cells  |   2023 | 7966817 |        96.66 | 1        |

## C. Sample material (tumour vs cultured cells)

median VAF, tumour samples: 0.44  |  cultured cells: 0.30

If tumour VAFs sit markedly lower, the 4 anchors may group together because host-cell
dilution pushes their shared variants near the threshold, not because of shared ancestry.
