# Gate 0b: LINCS L1000 prostate coverage

Generated 2026-12-02T07:25:46Z by scripts/gate0b_lincs_audit.py. Numbers only.


## phase1_GSE92742

- GSE92742_Broad_LINCS_cell_info.txt.gz: 2,528 bytes, retrieved 2026-12-02T07:19:47Z, SHA-512 check: match
- GSE92742_Broad_LINCS_pert_info.txt.gz: 1,138,509 bytes, retrieved 2026-12-02T07:19:48Z, SHA-512 check: match
- GSE92742_Broad_LINCS_sig_info.txt.gz: 11,124,404 bytes, retrieved 2026-12-02T07:19:48Z, SHA-512 check: match
- GSE92742_SHA512SUMS.txt.gz: 1,429 bytes, retrieved 2026-12-02T07:19:48Z, SHA-512 check: n/a (is the checksum file)
- GSE92742_Broad_LINCS_README.pdf: 26,382 bytes, retrieved 2026-12-02T07:19:48Z, SHA-512 check: not listed in SHA512SUMS

Tables: cell_info 98 rows, pert_info 51383 rows, sig_info 473647 rows.
All lines: 98. Compound signatures (all lines): 205034. Unique compounds (pert_id, all lines): 20413.

sig_info pert_type counts: {'trt_cp': 205034, 'trt_sh': 154993, 'trt_sh.cgs': 36720, 'trt_sh.css': 24368, 'trt_oe': 22205, 'ctl_vehicle': 14423, 'trt_lig': 8256, 'ctl_vector': 6826, 'ctl_untrt': 588, 'ctl_vector.cns': 137, 'ctl_vehicle.cns': 61, 'ctl_untrt.cns': 30, 'trt_oe.mut': 6}

### Prostate cell lines by primary_site (n = 5)

| cell_id | cell_type | primary_site | subtype | modification | sample_type |
|---|---|---|---|---|---|
| LNCAP | cell line | prostate | carcinoma/ prostate | -666 | tumor |
| PC3 | cell line | prostate | adenocarcinoma | -666 | tumor |
| PC3.101 | cell line | prostate | adenocarcinoma | genetically modified to stably express Cas9 protein | tumor |
| PC3.311 | cell line | prostate | adenocarcinoma | genetically modified to stably express Cas9 protein | tumor |
| VCAP | cell line | prostate | carcinoma | -666 | tumor |

### Per-line signature and compound counts

| cell_id | n_signatures_all_types | n_compound_signatures | n_unique_compounds_by_pert_id | n_unique_compounds_by_pert_iname |
|---|---|---|---|---|
| LNCAP | 0 | 0 | 0 | 0 |
| PC3 | 58945 | 23123 | 11150 | 10661 |
| PC3.101 | 0 | 0 | 0 | 0 |
| PC3.311 | 0 | 0 | 0 | 0 |
| VCAP | 68553 | 34753 | 15852 | 15542 |

Signatures by perturbation type per prostate line:

- LNCAP: {}
- PC3: {'trt_cp': 23123, 'trt_sh': 21190, 'trt_sh.cgs': 5166, 'trt_oe': 3197, 'trt_sh.css': 2763, 'ctl_vehicle': 1827, 'ctl_vector': 987, 'trt_lig': 592, 'ctl_untrt': 78, 'ctl_vector.cns': 18, 'ctl_untrt.cns': 2, 'ctl_vehicle.cns': 2}
- PC3.101: {}
- PC3.311: {}
- VCAP: {'trt_cp': 34753, 'trt_sh': 20804, 'trt_sh.cgs': 3641, 'trt_sh.css': 3196, 'ctl_vehicle': 2440, 'trt_oe': 1800, 'ctl_vector': 927, 'trt_lig': 886, 'ctl_untrt': 79, 'ctl_vector.cns': 20, 'ctl_untrt.cns': 5, 'ctl_vehicle.cns': 2}

### PROJECT.md lines of interest (name match)

| label | cell_id | primary_site | found |
|---|---|---|---|
| LNCaP | LNCAP | prostate | True |
| VCaP | VCAP | prostate | True |
| C4-2 | None | None | False |
| 22Rv1 | None | None | False |
| PC3 | PC3 | prostate | True |
| PC3 | PC3.101 | prostate | True |
| PC3 | PC3.311 | prostate | True |
| DU145 | None | None | False |
| NCI-H660 | None | None | False |
| LAPC4 | None | None | False |
| MDA-PCa-2b | None | None | False |

Name match but primary_site not prostate: []

primary_site prostate but not in name list: []

Compound signatures in prostate lines: 57876. Unique compounds in any prostate line (pert_id): 18675.

### Drug coverage (signature counts)

| drug | in_pert_info | pert_ids | <any line> | LNCAP | PC3 | PC3.101 | PC3.311 | VCAP |
|---|---|---|---|---|---|---|---|---|
| abiraterone | True | BRD-K55301415 | 11 | 0 | 2 | 0 | 0 | 2 |
| enzalutamide | True | BRD-K56851771 | 65 | 0 | 2 | 0 | 0 | 8 |
| docetaxel | True | BRD-K30618791/BRD-K42125900/BRD-K63265447 | 32 | 0 | 6 | 0 | 0 | 4 |
| cabazitaxel | False |  | 0 | 0 | 0 | 0 | 0 | 0 |
| olaparib | True | BRD-K02113016 | 179 | 0 | 2 | 0 | 0 | 74 |
| goserelin | True | BRD-A62434282 | 13 | 0 | 2 | 0 | 0 | 2 |
| flutamide | True | BRD-K28307902 | 139 | 0 | 23 | 0 | 0 | 4 |
| bicalutamide | True | BRD-A29485665 | 40 | 0 | 6 | 0 | 0 | 10 |

Dose and time of each searched-drug signature in prostate lines:

| drug | cell_id | pert_id | pert_iname | n_signatures | doses | times |
|---|---|---|---|---|---|---|
| abiraterone | PC3 | BRD-K55301415 | abiraterone | 2 | 10 µM | 24 h/6 h |
| abiraterone | VCAP | BRD-K55301415 | abiraterone | 2 | 10 µM | 24 h/6 h |
| enzalutamide | PC3 | BRD-K56851771 | enzalutamide | 2 | 100 nM | 24 h/6 h |
| enzalutamide | VCAP | BRD-K56851771 | enzalutamide | 8 | 1 µM/10 µM/100 nM/500 nM | 24 h/6 h |
| docetaxel | PC3 | BRD-K30618791 | docetaxel | 2 | 10 µM | 24 h/6 h |
| docetaxel | PC3 | BRD-K42125900 | docetaxel | 2 | 10 µM | 24 h/6 h |
| docetaxel | PC3 | BRD-K63265447 | docetaxel | 2 | 10 µM | 24 h/6 h |
| docetaxel | VCAP | BRD-K42125900 | docetaxel | 2 | 10 µM | 24 h/6 h |
| docetaxel | VCAP | BRD-K63265447 | docetaxel | 2 | 10 µM | 24 h/6 h |
| olaparib | PC3 | BRD-K02113016 | olaparib | 2 | 40 µM | 24 h/6 h |
| olaparib | VCAP | BRD-K02113016 | olaparib | 74 | 1 µM/10 µM/100 nM/20 µM/3 µM/40 µM/5 µM/500 nM | 24 h/6 h |
| goserelin | PC3 | BRD-A62434282 | goserelin | 2 | 10 µM | 24 h/6 h |
| goserelin | VCAP | BRD-A62434282 | goserelin | 2 | 10 µM | 24 h/6 h |
| flutamide | PC3 | BRD-K28307902 | flutamide | 23 | 1 nM/1 µM/10 nM/10 µM/100 nM/3 µM/30 µM/500 nM | 24 h/6 h |
| flutamide | VCAP | BRD-K28307902 | flutamide | 4 | 10 µM/30 µM | 24 h/6 h |
| bicalutamide | PC3 | BRD-A29485665 | bicalutamide | 6 | 10 µM | 24 h/6 h |
| bicalutamide | VCAP | BRD-A29485665 | bicalutamide | 10 | 1 µM/10 µM/500 nM | 24 h/6 h |

## phase2_GSE70138

- GSE70138_Broad_LINCS_cell_info_2017-04-28.txt.gz: 2,528 bytes, retrieved 2026-12-02T07:19:56Z, SHA-512 check: match
- GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz: 82,376 bytes, retrieved 2026-12-02T07:19:56Z, SHA-512 check: match
- GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz: 1,943,865 bytes, retrieved 2026-12-02T07:19:56Z, SHA-512 check: match
- GSE70138_SHA512SUMS.txt.gz: 1,071 bytes, retrieved 2026-12-02T07:19:56Z, SHA-512 check: n/a (is the checksum file)
- GSE70138_Broad_LINCS_README.pdf: 26,382 bytes, retrieved 2026-12-02T07:19:57Z, SHA-512 check: not listed in SHA512SUMS

Tables: cell_info 98 rows, pert_info 2170 rows, sig_info 118050 rows.
All lines: 98. Compound signatures (all lines): 107404. Unique compounds (pert_id, all lines): 1796.

sig_info pert_type counts: {'trt_cp': 107404, 'ctl_vehicle': 6467, 'trt_xpr': 3882, 'ctl_vector': 209, 'ctl_untrt': 88}

### Prostate cell lines by primary_site (n = 5)

| cell_id | cell_type | primary_site | subtype | modification | sample_type |
|---|---|---|---|---|---|
| LNCAP | cell line | prostate | carcinoma/ prostate | -666 | tumor |
| PC3 | cell line | prostate | adenocarcinoma | -666 | tumor |
| PC3.101 | cell line | prostate | adenocarcinoma | genetically modified to stably express Cas9 protein | tumor |
| PC3.311 | cell line | prostate | adenocarcinoma | genetically modified to stably express Cas9 protein | tumor |
| VCAP | cell line | prostate | carcinoma | -666 | tumor |

### Per-line signature and compound counts

| cell_id | n_signatures_all_types | n_compound_signatures | n_unique_compounds_by_pert_id | n_unique_compounds_by_pert_iname |
|---|---|---|---|---|
| LNCAP | 759 | 707 | 59 | 59 |
| PC3 | 12719 | 12031 | 1785 | 1760 |
| PC3.101 | 380 | 0 | 0 | 0 |
| PC3.311 | 380 | 0 | 0 | 0 |
| VCAP | 0 | 0 | 0 | 0 |

Signatures by perturbation type per prostate line:

- LNCAP: {'trt_cp': 707, 'ctl_vehicle': 52}
- PC3: {'trt_cp': 12031, 'ctl_vehicle': 688}
- PC3.101: {'trt_xpr': 353, 'ctl_vector': 19, 'ctl_untrt': 8}
- PC3.311: {'trt_xpr': 353, 'ctl_vector': 19, 'ctl_untrt': 8}
- VCAP: {}

### PROJECT.md lines of interest (name match)

| label | cell_id | primary_site | found |
|---|---|---|---|
| LNCaP | LNCAP | prostate | True |
| VCaP | VCAP | prostate | True |
| C4-2 | None | None | False |
| 22Rv1 | None | None | False |
| PC3 | PC3 | prostate | True |
| PC3 | PC3.101 | prostate | True |
| PC3 | PC3.311 | prostate | True |
| DU145 | None | None | False |
| NCI-H660 | None | None | False |
| LAPC4 | None | None | False |
| MDA-PCa-2b | None | None | False |

Name match but primary_site not prostate: []

primary_site prostate but not in name list: []

Compound signatures in prostate lines: 12738. Unique compounds in any prostate line (pert_id): 1785.

### Drug coverage (signature counts)

| drug | in_pert_info | pert_ids | <any line> | LNCAP | PC3 | PC3.101 | PC3.311 | VCAP |
|---|---|---|---|---|---|---|---|---|
| abiraterone | False |  | 0 | 0 | 0 | 0 | 0 | 0 |
| enzalutamide | True | BRD-K56851771 | 42 | 0 | 6 | 0 | 0 | 0 |
| docetaxel | True | BRD-A05821830 | 42 | 0 | 6 | 0 | 0 | 0 |
| cabazitaxel | True | BRD-K06858286 | 42 | 0 | 6 | 0 | 0 | 0 |
| olaparib | True | BRD-K02113016 | 284 | 0 | 21 | 0 | 0 | 0 |
| goserelin | False |  | 0 | 0 | 0 | 0 | 0 | 0 |
| flutamide | True | BRD-K28307902 | 42 | 0 | 6 | 0 | 0 | 0 |
| bicalutamide | True | BRD-A29485665 | 42 | 0 | 6 | 0 | 0 | 0 |

Dose and time of each searched-drug signature in prostate lines:

| drug | cell_id | pert_id | pert_iname | n_signatures | doses | times |
|---|---|---|---|---|---|---|
| enzalutamide | PC3 | BRD-K56851771 | enzalutamide | 6 | 0.04 um/0.12 um/0.37 um/1.11 um/10.0 um/3.33 um | 24 h |
| docetaxel | PC3 | BRD-A05821830 | docetaxel | 6 | 0.04 um/0.12 um/0.37 um/1.11 um/10.0 um/3.33 um | 24 h |
| cabazitaxel | PC3 | BRD-K06858286 | cabazitaxel | 6 | 0.04 um/0.12 um/0.37 um/1.11 um/10.0 um/3.33 um | 24 h |
| olaparib | PC3 | BRD-K02113016 | olaparib | 21 | 0.04 um/0.12 um/0.37 um/1.11 um/1.5 um/10.0 um/3.33 um | 24 h/6 h |
| flutamide | PC3 | BRD-K28307902 | flutamide | 6 | 0.04 um/0.12 um/0.37 um/1.11 um/10.0 um/3.33 um | 24 h |
| bicalutamide | PC3 | BRD-A29485665 | bicalutamide | 6 | 0.04 um/0.12 um/0.37 um/1.11 um/10.0 um/3.33 um | 24 h |

## Both releases combined (union by pert_id)

Unique compounds per prostate line: {'LNCAP': 59, 'PC3': 12099, 'VCAP': 15852}

Compound signatures per prostate line (sum of phases): {'LNCAP': 707, 'PC3': 35154, 'VCAP': 34753}

Unique compounds in any prostate line: 19622

Full compound list: results/gate0b/prostate_compounds_union.csv (one row per compound, signature counts per phase and line).
