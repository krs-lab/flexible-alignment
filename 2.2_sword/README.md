# SWORD2: Protein Domain Slicing :white_check_mark:

Hierarchical protein domain segmentation and structural partitioning using [SWORD2](https://github.com/DSIMB/SWORD2) via Protein Units (PUs) and Protein Peeling.

- **Author:** Visnu Chowdhury[cite: 1]
- **Lab / PI:** Schmitz Lab / Karl Schmitz[cite: 1]
- **Status:** in progress
- **Last updated:** 2026-11-23

---

## 0. To do :white_check_mark:

- [ ] Install on WS2 under 
- [ ] Test run on WS2
- [ ] Install on BIOMIX
- [ ] Test on BIOMIX 
- [ ] Compare WS2 and BIOMIX
- [ ] Batch run on WS2/BIOMIX
- [ ] Scale up 

---

## 1. Log 

```bash
# ===

### file transfer 
# remote to local 
rsync -avP krslab@server.ip:/remote/location/address/ .
# local to remote 
rsync -avP local_dir krslab@server.ip:/remote/location/address/

# ===

### Foldseek 
# to enable foldseek env; as installed inside conda env 
source /fast_disk/visnu/foldseek_env.sh

## Run Foldseek in TM-align and 3Di mode to get alignment scores + superimposed files at once 
chmod +x foldseek_dual_mode.sh
./foldseek_dual_mode.sh query_domain_dir/ target_domain_dir/ <label, dvd/dv200> <threads, default 8>
    # flags/arguments used: 
    # TMP :temporary working dir and subdirs for foldseek
    # 
    # in TMalign mode: 
    # --alignment-type 1 :uses TM-align mode
    # --exhaustive-search 1 :enables all-vs-all alignment
    # -e inf :no matches are filtered out
    # --exact-tmscore 1 :exact TM-score enabled
    # --tmalign-fast 0 :disables TMalign's fast mode
    # --tmalign-hit-order 1 :orders hits relative to query structure
    # --format-output "..." :outputs specified cols written in output
    # --threads :CPU threads intend to use 
    # --tmscore-threshold 0.1 :minimum TM-score cutoff
    # --tmscore-threshold-mode 1 :mode 1 normalizes TM-score against query len
    # --format-mode 5 :mode 5 outputs structural superimposition pdb files
    # 
    # in 3Di mode:
    # --alignment-type 2 :to run 3Di mode
    # -e 1000 :E-value threshold
    # -c 0: min coverage threshold (0% coverage threshold so none discarded)
    # --format-mode 5 :mode 5 outputs structural superimposition pdb files

## Analysis    
# transfer results to the local machine 
# individualize the TSV for each domains 
python3 foldseek_output_splitter_v0.py -i <aln_file_from_each_mode.tsv> -c <query_col> -o <output_dir>

# make a dir contain info required to make 2D plot
python3 condense_foldseek_v0.1.py -i-tma <tma-mode_aln_for_individual_query.tsv> -qtm <0.4> -i-3di <3di-mode_aln_for_individual_query.tsv> -bit-raw <13> -z-bit <2> -v-list <hits_to_highlight.csv> -dpi <600>

# ===

## Individual analyses
# to plot histograms for each query (TMalign mode) 
python3 histogram_foldseek_v1.6.py -i individual_fs_output/ -tmq 0.4 -v hits_to_highlight.csv -dpi 600

# plot histogram with raw bit score >=13 and modified zscore of raw bit >=2 (3Di mode)
python3 histogram_foldseek-3di_v1.8.py -i individual_fs_output_3di/ -bit-raw 13 -z-bit 2 -v hits_to_highlight.csv -dpi 600
```

---

## References :white_check_mark:

- Cretin G. et al. SWORD2: hierarchical analysis of protein 3D structures. Nucleic Acids Res (2022). https://doi.org/10.1093/nar/gkac370
- Postic G. et al. An ambiguity principle for assigning protein structural domains. Sci Adv (2017). https://doi.org/10.1126/sciadv.1600552

