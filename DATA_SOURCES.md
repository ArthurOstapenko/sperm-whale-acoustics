# Data Sources and Attribution

Third-party datasets are not redistributed in this repository. Some carry restrictive licenses, and others are tens of gigabytes of raw underwater audio. Use `scripts/download_data.py` to fetch the five small public CSV tables directly with SHA-256 verification. Retrieve the remaining archives from their official URLs below.

## S01 Dominica dialogues (`DominicaCodas.csv` and `sperm-whale-dialogues.csv`)

- **Creators:** Pratyusha Sharma, Shane Gero, Roger Payne, David F. Gruber, Daniela Rus, Antonio Torralba, and Jacob Andreas, with Project CETI and the Dominica Sperm Whale Project.
- **Paper:** *Contextual and combinatorial structure in sperm whale vocalisations*, *Nature Communications* (2024), https://doi.org/10.1038/s41467-024-47221-8.
- **Repository:** https://github.com/Project-CETI/sw-combinatoriality/tree/7228c8eed2cc27ddd23b74c51aeccec9d762389e.
- **Files and SHA-256:**
  - `sperm-whale-dialogues.csv`: `1856c8bf915cc5ae6f928aaa2036cbbc6ad8840bb6e4f6a96aaeb96953215da2`
  - `DominicaCodas.csv`: `53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45`
- **License note:** The paper is CC BY 4.0. No standalone license file was present in the code repository at that commit.

## S02 Pacific codas (`pacific_coda_data.csv`)

- **Creators:** Taylor A. Hersh, Shane Gero, Luke Rendell, Maurício Cantor, Lindy Weilgart, and colleagues.
- **Paper:** *Evidence from sperm whale clans of symbolic marking in non-human cultures*, *PNAS* (2022), https://doi.org/10.1073/pnas.2201692119.
- **Archive:** https://osf.io/ae6pd/ (table download: https://osf.io/download/9hwmj/?version=2, data dictionary: https://osf.io/download/2jhd4/).
- **SHA-256:** `96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf`.
- **License note:** No separate dataset license was listed in the OSF project metadata. Do not redistribute copies without permission from the authors.

## S03 Galápagos codas (`codasp.galapagos.20260423.csv`)

- **Creator:** Gašper Beguš (2026), *Spectral properties of sperm whale coda vowels off Galápagos Islands, Ecuador*.
- **Archive:** https://osf.io/xbaur/ (CSV download: https://osf.io/download/tgn2u/).
- **SHA-256:** `7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d`.
- **License note:** No separate dataset license was listed in the OSF project metadata. Do not redistribute copies.

## S04 May 2018 Dominica recordings (60 kHz FLAC and XLS)

- **Creators:** Guy Gubnitsky, Yaly Mevorach, Shane Gero, David F. Gruber, and Roee Diamant.
- **Paper:** *Automatic detection and annotation of eastern Caribbean sperm whale codas*, *Scientific Reports* (2025), https://doi.org/10.1038/s41598-025-97009-z.
- **Audio folder:** https://drive.google.com/drive/folders/1Q6jTnLI9OhtLmjRDMKodFG4sNUi2bCUE.
- **Worksheet folder:** https://drive.google.com/drive/folders/18QCPA8cVxPD4j2qKmZoVAfSkJGHuSi5K.
- **Notes:** 27 canonical FLAC and XLS pairs from May 20 and May 23, 2018 (`sw140a`, `sw140b`, `sw143a`). Independent of the 2014 to 2016 Dominica deployments.

## S05 2023 birth encounter (`Haifa_annotations.csv`)

- **Creators:** Yaniv Aluma, Zethra Baron, Ricardo Barrett, Courtney Baumgartner, Gašper Beguš, and colleagues, Project CETI, the Dominica Sperm Whale Project, and the University of Haifa annotation team.
- **Paper:** *Description of a collaborative sperm whale birth and shifts in coda vocal styles during key events*, *Scientific Reports* (2025), https://doi.org/10.1038/s41598-025-27438-3.
- **File:** https://drive.google.com/file/d/15y5Yt0IKtH9wzFNWkyzNdDUnhp-a62Kn/view.
- **SHA-256:** `a5be2fc8c5f35efd3b5f815de7c9fcd4791e1e1e1e7eda8c116e399372f1e5b7`.
- **License note:** The paper carries CC BY-NC-ND 4.0. Do not redistribute modified copies.

## S07 WhAM DSWP clips

- **Creators:** Orr Paradise, Pranav Muralikrishnan, Liangyuan Chen, Hugo Flores García, Bryan Pardo, Roee Diamant, David F. Gruber, Shane Gero, and Shafi Goldwasser, using audio collected by the Dominica Sperm Whale Project.
- **Paper:** *WhAM*, NeurIPS 2025, https://arxiv.org/abs/2512.02206.
- **Archive:** https://huggingface.co/datasets/orrp/DSWP (CC BY 4.0).
- **Important caveat:** As documented in Finding 8, clip durations match `DominicaCodas.csv` rows plus 1.000 s, and the 120 kHz clips overlap tag `sw061b` in S13. Do not treat S07 as an independent corpus from S01 or S13.

## S09 WhaleSonic northern Norway array

- **Creators:** Jörg Rychen, Arvid Berg, Jerome Cohen, Isabel Driscoll, Alexander Eckerle, Valeria Falletta, Olga Filatova, Lena Gies, Pascale Hatt, Adrian Hiss, Franziska Krimmer, Corinna Lorenz, Joseph Mine, Charlotte Mommsen, Florian Schmidt, Rik Ubaghs, Kaja Wierucka, and Richard Hahnloser (2026), ETH Zurich.
- **Archive:** https://doi.org/10.3929/ethz-b-000722140 (CC BY 4.0).
- **Files used for the loudspeaker audit:**
  - `2023-12-28--17-08-10--01-16-10.hdf5`, SHA-256 `6502d9f48d2beeaf44535db137bf19bf8de6a7503053cd95c7f2d9b08f6c58ca`
  - `2024-01-12--07-45-06--01-33-37.hdf5`, SHA-256 `3a1c555c2e6b7369643198966ac41a1c6c92d4b3b91006411e7d3a01f9cfc4f2`

## S13 Retagged Dominica 2014 to 2016 (`dswp-2014-2016-retagged-maor-2025.csv`)

- **Creators:** Maor Assayag, Shane Gero, Orr Paradise, and Roee Diamant.
- **Paper:** *Bioacoustics* (2026), https://doi.org/10.1080/09524622.2026.2684665.
- **Repository:** https://github.com/MaorAssayag/coda-sequences-relations-and-prediction/tree/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93.
- **File:** https://raw.githubusercontent.com/MaorAssayag/coda-sequences-relations-and-prediction/aab40e2bac7bf2dae2c3b9b2b752ba262b66fc93/dataset/dswp-2014-2016-retagged-maor-2025.csv.
- **SHA-256:** `17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856`.
- **License note:** The upstream repository contains conflicting Apache-2.0 and MIT notices. Do not redistribute the CSV without confirming terms with the authors.

## S14 CESCAB Western Mediterranean 240 kHz glider

- **Archive:** Zenodo 24695393 (2026), https://doi.org/10.5281/zenodo.24695393 (CC BY 4.0).
- **Files:** `2_CESCAB-annotation-table.txt` and clips extracted from `3_CESCAB-clips-flac.zip` (Cabrera Archipelago National Park, Balearic Sea, August and September 2024).

## Prior Literature Cited Across Findings

- Aluma et al. (2025), *Scientific Reports*, https://doi.org/10.1038/s41598-025-27438-3
- Assayag, Gero, Paradise, and Diamant (2026), *Bioacoustics*, https://doi.org/10.1080/09524622.2026.2684665
- Beguš et al. (2025), *Open Mind*, https://doi.org/10.1162/OPMI.a.252
- Bøttcher et al. (2018), *JASA* 144:365
- Cordivari (2026), EcoEvoRxiv preprint, https://doi.org/10.32942/X2F100
- Diamant et al. (2026), *Ecological Informatics*, https://doi.org/10.1016/j.ecoinf.2026.103881
- Gero et al. (2016), individual vocal signatures in 5R1 codas
- Gubnitsky et al. (2025), *Scientific Reports*, https://doi.org/10.1038/s41598-025-97009-z
- Hersh et al. (2022), *PNAS*, https://doi.org/10.1073/pnas.2201692119
- Rendell et al. (2026), *PNAS*, https://doi.org/10.1073/pnas.2609992123
- Schulz et al. (2008), *Animal Behaviour*, https://doi.org/10.1016/j.anbehav.2008.07.032
- Sharma et al. (2024), *Nature Communications*, https://doi.org/10.1038/s41467-024-47221-8
- Teloni et al. (2007), *J. Cetacean Res. Manage.* 9:127
- Videsen et al. (2026), *Ann. N.Y. Acad. Sci.* 1559:e70289
- WhaleLM (2024), bioRxiv preprint, https://doi.org/10.1101/2024.10.31.621071
- Youngblood (2025), *Science Advances*, https://pmc.ncbi.nlm.nih.gov/articles/PMC11797547
- Zimmer et al. (2005), *JASA* 118:3337
