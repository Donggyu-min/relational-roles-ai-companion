# Relational roles in human–AI companionship and mental well-being

Analysis code for the manuscript "Relational roles in human–AI companionship and mental well-being".

## Contents

- `analysis.do`: all analyses reported in the manuscript and Supplementary Information, in one Stata do-file.

## Software

Stata 14.1. No user-written packages are required.

## Data

The data were provided by an industry partner and are not publicly available because they contain potentially sensitive personal information. De-identified data sufficient to reproduce the main analyses may be made available from the corresponding author upon reasonable request, subject to approval by the industry partner and the institutional review board.

The do-file expects three data files in the working directory:

- `survey_data.dta`: user-week panel of weekly mental well-being surveys
- `conversation_data.dta`: user-conversation data
- `imputed_data.dta`: user-week panel with imputed post-dropout outcomes

## Condition indicators

At the start of each analysis, `analysis.do` renames the original group indicators in the data files so that they match the manuscript:

| Variable in `analysis.do` | Condition | Original indicator |
|---|---|---|
| `C` | Control (casual conversation); reference category | `T1` |
| `T1` | Attachment | `T3` |
| `T2` | Caregiving | `T2` |
| `T3` | Affiliation | `T4` |

Interactions with social isolation are named `T1Xisolation`, `T2Xisolation` and `T3Xisolation`.

## Structure of `analysis.do`

1. Randomization check (Supplementary Table 3)
2. Conversation outcomes (Fig. 3, Supplementary Table 1)
3. Effects on mental well-being: OLS, Heckman two-step and IPCW (Table 2)
4. Heterogeneity by social isolation (Table 3)
5. Additional statistics reported in the text (Holm correction, equivalence tests, sensitivity power analysis, Cronbach's α, survey completion by condition)
6. Sensitivity to imputation of post-dropout outcomes (Supplementary Table 2)

## Contact

Donggyu (David) Min (donggyu.min@kaist.ac.kr)
