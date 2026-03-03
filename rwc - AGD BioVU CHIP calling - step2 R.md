# setup


```R
suppressPackageStartupMessages({
    library(tidyverse)
    library(arrow)
    library(broom)
    library(glue)
    library(furrr)
    library(progressr)
    library(CortyKit2)
})
```


```R
do_localize_data = FALSE
```


```R
WORKSPACE_BUCKET = Sys.getenv('WORKSPACE_BUCKET')
```


```R
WORKSPACE_BUCKET
```

# load baseline data (agd_baseline_data_250k.csv)

## shifted sample dates


```R
# uploaded from local computer
if (do_localize_data) {
    gscp(glue('{WORKSPACE_BUCKET}/BioVU_CHIP_calls/AGD250kcohortshiftedsampledates.csv'))
}
```


```R
read_csv('AGD250kcohortshiftedsampledates.csv', col_types = 'c_c') |>
mutate(SHIFTED_SAMPLE_DATE = parse_date(SHIFTED_SAMPLE_DATE, '%m/%d/%Y')) |>
glimpse() ->
shifted_sample_dates
```


```R
shifted_sample_dates |>
ggplot(aes(x = SHIFTED_SAMPLE_DATE)) + 
geom_histogram()
```

## sample-GRID map


```R
# transfer from bicklab main storage (uploaded by Brian)
if (do_localize_data) {
    gscp(glue('gs://bicklab-main-storage/Data/BioVU/ICA/sample_maps/AGD_March_2025_SampleIDMap.csv'))
}
```


```R
read_csv('AGD_March_2025_SampleIDMap.csv', show_col_types = FALSE) |>
select(GRID, SAMPLE_ID) |>
glimpse() ->
grid_sample_map
```

## load demographics from 'rwc - AGD make phecodes'


```R
read_csv('demog_of_agd.csv', col_types = 'cccc') |>
mutate(birth_date = as_date(birth_date)) |> 
glimpse() ->
demog_of_agd
```

## load TERT promoter data


```R
if (do_localize_data) {
    gscp('gs://fc-secure-95fec9d6-9173-477a-822e-cad4b97c8f0d/submissions/02d5a4b5-ac8c-4221-80e7-221b3e70d001/subsetting_plink_files/9706989d-1449-40af-ab5a-45279a8c2649/call-Subset/TERT.vcf')
}
```


```R
read_tsv('TERT.vcf', comment = '##') -> tert_raw
```


```R
dim(tert_raw)
```


```R
as_tibble(t(tert_raw)) |>
mutate(ID = names(tert_raw)) |>
select(ID, V60) |>
filter(str_detect(ID, '^R') & ID != 'REF') |>
transmute(
    GRID = str_split_i(ID, '_', 1),
    rs7705526 = V60
) |>
glimpse() ->
TERT_var
```

## load phecodes from 'rwc - AGD make phecodes'


```R
# gscp('gs://bicklab-main-storage/Data/BioVU/Phecodes/phecodex_counts_of_agd.parquet')
```


```R
read_parquet('phecodex_counts_of_agd.parquet') |> 
mutate(
    person_id = as.character(person_id),
    date_first_dx = as_date(date_first_dx)
) |>
glimpse() ->
phecodex_of_agd
```


```R
phecodex_of_agd |>
filter(str_detect(phecode, '^CA_12'), !str_detect(phecode, '^CA_128')) |>
group_by(person_id) |>
summarise(
    date_first_hemeca = min(date_first_dx),
    age_first_hemeca = min(age_first_dx)
) |>
glimpse() ->
first_hemeca_of_agd
```

## join all metadata together


```R
demog_of_agd |>
# filter(!is.na(birth_date)) |> # removes none
inner_join(grid_sample_map, by = 'GRID') |>
# filter(!is.na(SAMPLE_ID)) |> # 1,758 with no sample ID -- drop
inner_join(shifted_sample_dates, by = 'GRID') |>
# filter(!is.na(SHIFTED_SAMPLE_DATE)) |> # removes none
mutate(age_at_biosample = round(CortyKit2::years_between(birth_date, SHIFTED_SAMPLE_DATE))) |>
inner_join(TERT_var, by = 'GRID') |>
left_join(first_hemeca_of_agd, by = 'person_id') |>
glimpse() ->
baseline_data
```


```R
write_csv(baseline_data, 'agd_baseline_data_250k.csv')
```

# manually review variants that need manualreview (mr_passing.csv)


```R
mr_raw = read_parquet(
    'ManualReviewVariants_BioVU_Results_CHIPAnnotationandFiltering_variants_unpacked_allmonths.parquet'
)
```


```R
glimpse(mr_raw)
```


```R
dim(mr_raw)
```


```R
mr_raw |> count(Gene.refGene)
```


```R
mr_raw |> count(GT)
```


```R
# these are the only genes
dnmt3a_regex = '732del|752del'
kit_regex = '503ins|650del|579del|55[1-9]del'
mpl_regex = '513del|W51[5-8].*[K|T]'
```


```R
mr_raw |>
filter(
    Gene.refGene == 'MPL' & str_detect(NonsynOI, mpl_regex) |
    Gene.refGene == 'KIT' & str_detect(NonsynOI, kit_regex) |
    Gene.refGene == 'DNMT3A' & str_detect(NonsynOI, dnmt3a_regex)
) |>
filter(GT == '0/1') |>
glimpse() ->
mr_passing
```


```R
mr_passing |> count(GT)
```


```R
write_csv(mr_passing, 'mr_passing.csv')
```

# explore eploratory loci (IDH2_R140.csv and persons_w_annovar.csv)


```R
allvars_raw = read_parquet(
    'AnnovarTxt_BioVU_Results_CHIPAnnotationandFiltering_variants_unpacked_allmonths.parquet'
)
```


```R
allvars_raw |>
filter(Gene.refGene == 'IDH1' | Gene.refGene == 'IDH2') |>
nrow()
```


```R
allvars_raw |>
filter(Gene.refGene == 'IDH2', str_detect(AAChange.refGene, 'R140')) |>
mutate(across(Start:Otherinfo13, as.character)) |>
glimpse() ->
IDH2_R140
```


```R
IDH2_R140 |> count(GT)
```


```R
write_csv(IDH2_R140, 'IDH2_R140.csv')
```

# flag likely germline variants (variants_w_binom_ps.rds)


```R
wl_raw = read_parquet(
    'WhitelistFilteredVariants_BioVU_Results_CHIPAnnotationandFiltering_variants_unpacked_allmonths.parquet'
)
```


```R
bind_rows(
    wl_raw,
    mr_passing,
    IDH2_R140,
) |>
select(-starts_with('Other')) |>
filter(!str_detect(GT, '\\|')) |>
glimpse() ->
vars_unpacked
```


```R
vars_unpacked |> count(GT)
```


```R
vars_unpacked |>
mutate(
    binom_p_val = map2_dbl(.f = binom_05_p_val, .x = AD_1, .y = AD_2)
) |>
glimpse() ->
variants_w_binom_ps
```


```R
write_rds(variants_w_binom_ps, 'variants_w_binom_ps.rds')
```

# flag hotpots (vars_hotspot_flagged.rds)


```R
baseline_data = read_csv('agd_baseline_data_250k.csv')
```


```R
# we leave in all variants at this phase
# e.g. dont yet remove those that 'fail' binom test
variants_w_binom_ps |>
count(Gene.refGene, Start, End, NonsynOI, sort = TRUE) |>
filter(n > 15) |>
glimpse() ->
hotspots
```


```R
hotspots |>
count(Gene.refGene, sort = TRUE) |>
print() |>
pull(Gene.refGene) ->
genes_w_hotspots
```


```R
calc_p_val_lrt = function(null_model, predictor) {
    full_model <- update(null_model, formula = as.formula(paste("~ . +", predictor)))
    return(anova(null_model, full_model, test = "LRT")$`Pr(>Chi)`[2])
}
```


```R
# Process hotspots with progress bar
hotspots_w_pvals <- hotspots |>
mutate(
    hotspot_id = row_number(),
    hotspot_age_p_val = NA_real_,
    hotspot_tert_p_val = NA_real_
)

n = nrow(hotspots)
# n = 3
pb <- txtProgressBar(max = n, style = 3)
for (i in seq_len(n)) {
    vars_this_hotspot <- variants_w_binom_ps |>
    filter(
        Gene.refGene == hotspots_w_pvals$Gene.refGene[i],
        Start == hotspots_w_pvals$Start[i],
        End == hotspots_w_pvals$End[i],
        NonsynOI == hotspots_w_pvals$NonsynOI[i]
    )

    null_model <- glm(formula = has_variant ~ 1, 
                      data = mutate(baseline_data, 
                                    has_variant = SAMPLE_ID %in% vars_this_hotspot$Sample))
    hotspots_w_pvals$hotspot_age_p_val[i] <- calc_p_val_lrt(null_model, "age_at_biosample")
    hotspots_w_pvals$hotspot_tert_p_val[i] <- calc_p_val_lrt(null_model, "rs7705526")

    setTxtProgressBar(pb, i)
}
close(pb)
```


```R
hotspots_w_pvals |> glimpse()
```


```R
plot(
    hotspots_w_pvals$hotspot_age_p_val, 
    hotspots_w_pvals$hotspot_tert_p_val)
```


```R
# variants_binom_passing |>
variants_w_binom_ps |>
left_join(rename(hotspots_w_pvals, hotspot_n = n),
          by = c('Gene.refGene', 'Start', 'End', 'NonsynOI')) |>
glimpse() ->
vars_hotspot_flagged
```


```R
write_rds(
    vars_hotspot_flagged,
    'vars_hotspot_flagged.rds'
)
```

# flag genes


```R
'vars_hotspot_flagged.rds' |> 
read_rds() |>
mutate(Sample = coalesce(Sample, 
                         str_split_i(string = source_file, pattern = '\\.', i = 1))) |>
glimpse() ->
vars_hotspot_flagged
```


```R
vars_hotspot_flagged |>
group_by(Gene.refGene) |>
count(sort = TRUE) ->
gene_names_w_counts
```


```R
gene_names_w_counts
```


```R
# # problem: some variants were labelled based on their GRID rather than SAMPLE_ID
# vars_hotspot_flagged |>
# filter(str_detect(Sample, '^R')) |>
# glimpse()
```


```R
baseline_data = read_csv('agd_baseline_data_250k.csv', show_col_types = FALSE) |> glimpse()
```


```R
# solution: create a lookup table with SAMPLE_ID as values and GRID as names
lookup_tbl = set_names(x = baseline_data$SAMPLE_ID, nm = baseline_data$GRID)
```


```R
# head(lookup_tbl)
```


```R
vars_hotspot_flagged |>
filter(str_detect(Sample, '^R')) |>
pull(Sample) ->
GRIDs_to_map
```


```R
mean(GRIDs_to_map %in% baseline_data$GRID)
```


```R
vars_hotspot_flagged |>
mutate(SAMPLE_ID = ifelse(str_detect(Sample, '^R'), 
                          lookup_tbl[Sample], 
                          as.numeric(Sample))) |>
# count(is.na(SAMPLE_ID))
# only one GRID failed to map...just drop it and move on
filter(!is.na(SAMPLE_ID)) |>
glimpse() ->
vars_hotspot_flagged_w_SAMPLE_ID
```


```R
baseline_data |>
left_join(
    vars_hotspot_flagged_w_SAMPLE_ID,
    by = 'SAMPLE_ID'
) |>
# pull(Gene.refGene) |> table()
mutate(Gene.refGene = ifelse(is.na(Gene.refGene), 'none', Gene.refGene)) |>
select(-ends_with('list')) |>
glimpse() ->
baseline_data_w_pcvs
```


```R
age_ps = list()
tert_ps = list()
hemeca_ps = list()

for (gene_name in gene_names_w_counts$Gene.refGene) {

    message(gene_name)

    baseline_data_w_pcvs |>
    mutate(has_this_chip = ifelse(Gene.refGene == gene_name, TRUE, FALSE)) |>
    mutate(had_hemeca = !is.na(date_first_hemeca)) |>
    arrange(desc(has_this_chip)) |>
    distinct(person_id, .keep_all = TRUE) ->
    data_this_gene
        
    data_this_gene |>
    glm(formula = has_this_chip ~ age_at_biosample, data = _, family='binomial') |>
    tidy() |>
    filter(str_detect(term, 'age_at_biosample')) |>
    pull(`p.value`) ->
    age_ps[[gene_name]]
    
    data_this_gene |>
    glm(formula = has_this_chip ~ rs7705526 != '0/0', data = _, family='binomial') |>
    tidy() |>
    filter(str_detect(term, 'rs7705526')) |>
    pull(`p.value`) ->
    tert_ps[[gene_name]]
    
    data_this_gene |>
    glm(formula = has_this_chip ~ had_hemeca, data = _, family='binomial') |>
    tidy() |>
    filter(str_detect(term, 'had_hemeca')) |>
    pull(`p.value`) ->
    hemeca_ps[[gene_name]]
}
```


```R
gene_assocs = tibble(
    gene = gene_names_w_counts$Gene.refGene,
    gene_age_p_val = unlist(age_ps),
    gene_tert_p_val = unlist(tert_ps),
    gene_hemeca_p_val = unlist(hemeca_ps)
)
```


```R
# check whether any genes not associated with age, nor tert promoter, nor heme cancer
gene_assocs |> 
filter(gene_age_p_val > 0.1, gene_tert_p_val > 0.1, gene_hemeca_p_val > 0.1)
```


```R
vars_hotspot_flagged_w_SAMPLE_ID |>
left_join(
    gene_assocs,
    by = c('Gene.refGene' = 'gene')
)|>
glimpse() ->
vars_gene_flagged
```


```R
vars_gene_flagged |>
distinct(SAMPLE_ID, Gene.refGene, Start, End, Ref, Alt, AF, .keep_all = TRUE) |>
select(-cosmic70, -starts_with('wl.')) |>
select(-manualreview, -file_path, -source_file) |>
left_join(select(baseline_data, SAMPLE_ID, GRID), y = _) |>
glimpse() ->
putative_chip_vars_flagged
```


```R
putative_chip_vars_flagged |>
glimpse() |>
write_rds(file = 'putative_chip_vars_nofilters.RDS')
```

# prep files for internal use


```R
# gscp(glue('{WORKSPACE_BUCKET}/rcorty/agd_baseline_data_250k.csv'))
```


```R
# gscp(glue('{WORKSPACE_BUCKET}/rcorty/putative_chip_vars_nofilters.RDS'))
```


```R
'agd_baseline_data_250k.csv' |>
read_csv(show_col_types = FALSE) |>
# select(-rs7705526) |>
glimpse() ->
baseline_data
```


```R
'putative_chip_vars_nofilters.RDS' |>
read_rds() |>
filter(!((Gene.refGene %in% c('TET2', 'CBL')) & 
         (ExonicFunc.refGene == 'nonsynonymous SNV') & 
         (binom_p_val > 0.01))) |>
filter(NonsynOI %nin% c('G646Wfs*12', 'E635Rfs*15')) |>
distinct(GRID, Start, End, AF, .keep_all = TRUE) |>
# mutate(AF = as.numeric(AF)) |>
glimpse() ->
pcvs_to_filter
```


```R
filter_pcvs = function(DP_min_acceptable, AD2_min_acceptable, bs_or_os = c('bs', 'os')) {

    bs_or_os = match.arg(bs_or_os)
    fxry_min = ifelse(bs_or_os == 'bs', 1, 0)
    
    pcvs_to_filter |>
    filter(DP >= DP_min_acceptable, AD_2 >= AD2_min_acceptable, F1R2_2 >= fxry_min, F2R1_2 >= fxry_min) |>
    select(SAMPLE_ID, GRID, Gene.refGene:NonsynOI, GT, AF, DP, AD_1:F2R1_4) |>
    rowwise() |>
    mutate(AF = max(as.numeric(unlist(str_split(AF, pattern = ',')))))
}
```


```R
chip_vars_to_byperson = function(chip_vars) {
    chip_vars |>
    group_by(GRID) |>
    summarise(
        chip_genes = paste(Gene.refGene, collapse = '|'),
        chip_variants = paste(NonsynOI, collapse = '|'),
        chip_afs = paste(AF, collapse = '|')
    ) |>
    left_join(baseline_data, y = _, by = 'GRID')
} 
```


```R
filter_pcvs(15, 3, 'bs') |>
glimpse() |>
chip_vars_to_byperson() |>
write_tsv(glue('chip_calls_byperson_DP_15p_AD2_3p_bs_{today()}.tsv'))
```


```R
filter_pcvs(20, 3, 'bs') |>
# glimpse() |>
chip_vars_to_byperson() |>
glimpse() |>
write_tsv(glue('chip_calls_byperson_DP_20p_AD2_3p_bs_{today()}.tsv'))
```


```R
library(survival)
```


```R
'phecodex_counts_of_agd_20250831release.tsv' |> 
read_tsv() |>
group_by(person_id) |>
summarise(date_last_seen = max(date_first_dx)) ->
censoring_df
```


```R
'chip_calls_byperson_DP_20p_AD2_3p_bs_2026-02-12.tsv' |>
read_tsv(show_col_types = FALSE) |>
filter(is.na(age_first_hemeca) | age_first_hemeca > age_at_biosample) |>
left_join(censoring_df, by = 'person_id') |> 
mutate(age_last_seen = years_between(birth_date, date_last_seen)) |>
mutate(study_end_date = if_else(is.na(age_first_hemeca), date_last_seen, date_first_hemeca)) |>
# filter(is.na(chip_genes) | str_detect(chip_genes, 'P53')) |>
# filter(is.na(chip_genes) | str_detect(chip_genes, 'TET2')) |>
transmute(person_id,
          GRID,
          time_on_study = years_between(SHIFTED_SAMPLE_DATE, study_end_date),
          age_at_biosample,
          age2 = age_at_biosample^2,
          entry = age_at_biosample,          
          exit = if_else(is.na(age_first_hemeca), age_last_seen, age_first_hemeca),
          event = !is.na(age_first_hemeca),
          has_chip = !is.na(chip_genes)) |>
filter(exit > entry + 1) ->
surv_df
```


```R
surv_df |> 
filter(GRID %in% agd_35k$GRID) |>
count(has_chip)
# coxph(Surv(time = time_on_study, event = event) ~ has_chip + age_at_biosample + age2, data = _)
```


```R
coxph(Surv(time = entry, time2 = exit, event = event) ~ has_chip, data = surv_df)
# coxph(Surv(time = time_on_study, event = event) ~ has_chip + age_at_biosample + age2, data = _)
```

