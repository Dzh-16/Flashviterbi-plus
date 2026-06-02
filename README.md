# FLASH

Local research codebase for FLASH Viterbi and FLASH-BS Viterbi experiments.

## Included

- simulation-side C variants under `src/program/simu/`
- real-data C variants under `src/program/real/`
- synthetic and real-data generators under `src/generator/`
- experiment runners under `src/`
- current project status note in `CURRENT_STATUS.md`

## Excluded From Git

The repository intentionally excludes:

- raw and derived datasets under `data/`
- generated inputs under `src/input/`
- experiment outputs under `src/result/`
- compiled binaries and temporary build artifacts

This keeps the repository focused on versioning source code and experiment workflow.
