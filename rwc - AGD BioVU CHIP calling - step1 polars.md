```python
TARGET_FILES = [
    "ManualReviewVariants_BioVU_Results_CHIPAnnotationandFiltering",
    "WhitelistFilteredVariants_BioVU_Results_CHIPAnnotationandFiltering",
    "AnnovarTxt_BioVU_Results_CHIPAnnotationandFiltering"
]
```


```python
do_localize = True
do_unzip = True
do_combine_pts = True
do_depth_flagging = True
do_combine_months = True
```


```python
# ! pip install polars
```


```python
import polars as pl

from pathlib import Path
from IPython.display import display, HTML
from tqdm.notebook import tqdm
import subprocess
import os
import zipfile
import glob
from datetime import datetime
from typing import Union
```


```python
MONTHS = ['March_2024', 'June_2024', 'September_2024', 'December_2024', 'March_2025']
```


```python
def now():
    return datetime.now().replace(microsecond=0)
```

# localize data and unzip


```python
def run_gsutil_command(cmd):
    """Run a gsutil command and return result"""
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, check=True, shell=True)
        return result.stdout
    except subprocess.CalledProcessError as e:
        raise Exception(f"gsutil command failed. Error: {e.stderr}")
```


```python
def download_chip_files(base_dir="/home/jupyter/chip_data"):
    """Download CHIP annotation files using gsutil."""
    
    BUCKET_PATH = 'gs://bicklab-main-storage/Data/BioVU/ICA'
    
    local_base_dir = Path(base_dir)
    local_base_dir.mkdir(parents=True, exist_ok=True)
    
    results = []
    for month in tqdm(MONTHS, desc='Processing months'):
        for file in tqdm(TARGET_FILES, desc=f"Files for {month}", leave=False):
            gcs_path = f"{BUCKET_PATH}/AGD_Data_{month}/chip_annotation_and_filtering_results/{file}.zip"
            local_path = local_base_dir / month / (file + '.zip')
            local_path.parent.mkdir(exist_ok=True)
            
            try:
                run_gsutil_command(f"gsutil cp {gcs_path} {local_path}")
                results.append({
                    'month': month,
                    'file': file,
                    'status': 'Success',
                    'size_mb': round(local_path.stat().st_size / (1024 * 1024), 2),
                })
            except Exception as e:
                results.append({
                    'month': month,
                    'file': file,
                    'status': f'Failed: {str(e)}',
                })
    
    df = pl.DataFrame(results)
    print(f"\nDownloaded {df.filter(pl.col('status') == 'Success').height} out of {len(MONTHS) * len(TARGET_FILES)} files")
    
    return df
```


```python
if do_localize:
    download_result = download_chip_files()
```


```python
if do_localize:
    with pl.Config(tbl_rows=15):
        print(download_result)
```


```python
! ls /home/jupyter/chip_data/*/
```


```python
def unzip_chip_files(base_dir="/home/jupyter/chip_data"):
    """Unzip chip files for March, June, and September"""
    results = []
    
    for month_dir in tqdm([d for d in Path(base_dir).glob("*") if d.name in MONTHS and d.is_dir()], desc="Unzipping"):
        for zip_file in month_dir.glob("*.zip"):
            extract_dir = zip_file.with_suffix('')
            
            if extract_dir.exists() and any(extract_dir.iterdir()):
                results.append({'month': month_dir.name, 'file': zip_file.name, 'status': 'Skipped (already extracted)'})
                continue
                
            try:
                extract_dir.mkdir(exist_ok=True)
                with zipfile.ZipFile(zip_file, 'r') as zf:
                    zf.extractall(extract_dir)
                results.append({'month': month_dir.name, 'file': zip_file.name, 'status': 'Success'})
            except Exception as e:
                results.append({'month': month_dir.name, 'file': zip_file.name, 'status': f'Failed: {str(e)}'})
    
    df = pl.DataFrame(results)
    print(f"\nProcessed {df.height} files:")
    print(f"- Success: {df.filter(pl.col('status') == 'Success').height}")
    print(f"- Skipped: {df.filter(pl.col('status') == 'Skipped (already extracted)').height}")
    print(f"- Failed: {df.filter(pl.col('status').str.contains('Failed')).height}")
    print(df)
    return df
```


```python
if do_unzip:
    unzip_result = unzip_chip_files()
```


```python
if do_unzip:
    with pl.Config(tbl_rows=15):
        print(unzip_result)
```

# combine all pts per call list type and per batch


```python
def get_file_info(variant_dir):
    csv_files = list(variant_dir.glob('*.csv'))
    txt_files = list(variant_dir.glob('*.txt'))
    file_type = 'csv' if len(csv_files) > len(txt_files) else 'txt'
    files = csv_files if file_type == 'csv' else txt_files
    return file_type, len(files), files
```


```python
def combine_variant_files(fn: str, base_dir: str = "/home/jupyter/chip_data", schema_files: int = 1000):
    start_time = now()
    print(f"\nStarting {fn}...\n")
    
    for month in MONTHS:
        variant_dir = Path(base_dir) / month / fn / fn
        if not variant_dir.exists():
            print(f"[{now()}] Skipping {month}: Directory not found")
            continue
            
        try:
            file_type, file_count, files = get_file_info(variant_dir)
            if not file_count:
                print(f"[{now()}] No {file_type} files found in {month}")
                continue
            print(f"[{now()}] Found {file_count} {file_type} files in {month}")
            delimiter = ',' if file_type == 'csv' else '\t'
            
            print(f"[{now()}] Building schema from first {schema_files} files...")
            schema = pl.concat([
                pl.read_csv(f, separator=delimiter).with_columns(pl.lit(month).alias('batch'))
                for f in files[:schema_files]
            ], how='diagonal_relaxed').schema
            
            print(f"[{now()}] Loading all {file_count} files using schema...")
            df = pl.scan_csv(
                f"{variant_dir}/*.{file_type}", 
                schema=schema,
                separator=delimiter,
                include_file_paths='file_path'
            ).with_columns([
                pl.lit(month).alias('batch'),
                pl.col('file_path').str.extract(r'/([^/]+)\.(?:csv|txt)$').alias('source_file')
            ]).collect()
            
            output_file = f"{month}_{fn}_variants.parquet"
            df.write_parquet(output_file, compression="snappy")
            
            size_mb = Path(output_file).stat().st_size / (1024 * 1024)
            print(f"[{now()}] Completed {month}. Output size: {size_mb:.1f}MB")
        except Exception as e:
            print(f"[{now()}] Failed processing {month}: {str(e)}")
    
    print(f"[{now()}] Finished processing {fn}.\nTotal time: {now() - start_time}\n")
```


```python
if do_combine_pts:
    for tf in TARGET_FILES:
        combine_variant_files(tf)
```


```python
! ls *_variants.parquet
```

# depth-based flagging


```python
def process_genetic_data(df):

    df_widened = (df
        .with_columns(pl.col("Otherinfo13").str.split(":").alias("otherinfo_split"))
        .with_columns([
            pl.col("otherinfo_split").list.get(0).alias("GT"),
            pl.col("otherinfo_split").list.get(1).alias("AD"),
            pl.col("otherinfo_split").list.get(2).alias("AF"),
            pl.col("otherinfo_split").list.get(3).alias("DP"),
            pl.col("otherinfo_split").list.get(4).alias("F1R2"),
            pl.col("otherinfo_split").list.get(5).alias("F2R1")
        ])
        .with_columns(pl.col("GT").str.count_matches(r"(\|)|/").gt(1).alias("multi_allelic"))
        .drop("otherinfo_split")
    )

    return df_widened
```


```python
def unpack_variant_fields(vars):
    """Parse, sort, and safely unpack AD, F1R2, and F2R1 into scalar columns."""
    return (
        vars
        .with_columns([
            pl.col("DP").cast(pl.UInt32).alias("DP"),

            pl.col("AD").str.split(",")
                .list.eval(pl.element().cast(pl.UInt32))
                .list.sort(descending=True)
                .alias("AD_list"),

            pl.col("F1R2").str.split(",")
                .list.eval(pl.element().cast(pl.UInt32))
                .list.sort(descending=True)
                .alias("F1R2_list"),

            pl.col("F2R1").str.split(",")
                .list.eval(pl.element().cast(pl.UInt32))
                .list.sort(descending=True)
                .alias("F2R1_list"),
        ])
        .with_columns([
            # Use safe slice().first() to avoid out-of-bounds
            # during devel, we learned that get() fails on an out of bounds request
            pl.col("AD_list").list.slice(0, 1).list.first().alias("AD_1"),
            pl.col("AD_list").list.slice(1, 1).list.first().alias("AD_2"),
            pl.col("AD_list").list.slice(2, 1).list.first().alias("AD_3"),
            pl.col("AD_list").list.slice(3, 1).list.first().alias("AD_4"),

            pl.col("F1R2_list").list.slice(0, 1).list.first().alias("F1R2_1"),
            pl.col("F1R2_list").list.slice(1, 1).list.first().alias("F1R2_2"),
            pl.col("F1R2_list").list.slice(2, 1).list.first().alias("F1R2_3"),
            pl.col("F1R2_list").list.slice(3, 1).list.first().alias("F1R2_4"),

            pl.col("F2R1_list").list.slice(0, 1).list.first().alias("F2R1_1"),
            pl.col("F2R1_list").list.slice(1, 1).list.first().alias("F2R1_2"),
            pl.col("F2R1_list").list.slice(2, 1).list.first().alias("F2R1_3"),
            pl.col("F2R1_list").list.slice(3, 1).list.first().alias("F2R1_4"),
        ])
        .drop(["AD_list", "F1R2_list", "F2R1_list"])
    )

```


```python
if do_depth_flagging:
    for month in MONTHS:
        for tf in TARGET_FILES:
            start_time = now()
            fn = f"{month}_{tf}_variants.parquet"
            print(f"\n[{start_time}] Started reading {fn[:50]}")

            vars_raw = pl.read_parquet(fn)
            print(f"vars_raw size: {vars_raw.shape}")

            vars_wide = process_genetic_data(vars_raw)
            print(f"vars_wide size: {vars_wide.shape}")

            vars_unpacked = unpack_variant_fields(vars_wide)
            output_fn = f"{month}_{tf}_variants_unpacked.parquet"
            vars_unpacked.write_parquet(output_fn)
            print(f"Saved combined variants to {output_fn} (size: {vars_unpacked.shape})")

            print(f"Finished...(took {now() - start_time})")
```


```python
! ls *_variants_unpacked.parquet
```

# combine months / AKA batches


```python
def glimpse(df: Union[pl.DataFrame, pl.LazyFrame], n_rows: int = 5) -> None:
    
    # Convert LazyFrame to DataFrame if needed
    if isinstance(df, pl.LazyFrame):
        df = df.collect()
    
    # Get basic dataframe info
    n_rows_total = len(df)
    n_cols = len(df.columns)
    
    # Print dataframe dimensions
    print(f"Rows: {n_rows_total}")
    print(f"Columns: {n_cols}")
    print("-" * 50)
    
    # Get column info and sample values
    for col in df.columns:
        # Get dtype
        dtype = str(df[col].dtype)
        
        # Get number of unique values
        n_unique = df[col].n_unique()
        
        # Get sample values (handling null values)
        sample_values = df[col].drop_nulls().head(n_rows).to_list()
        sample_str = str(sample_values)
        if len(sample_str) > 50:
            sample_str = sample_str[:47] + "..."
            
        # Get number of null values
        n_nulls = df[col].null_count()
        null_info = f" ({n_nulls} nulls)" if n_nulls > 0 else ""
        
        # Print column summary
        print(f"{col:<20} {dtype:<12} {n_unique:>5} unique{null_info}")
        print(f"{' '*20} {sample_str}")
```


```python
if do_combine_months:
    for tf in TARGET_FILES:
        print(tf)
        combined_vars = pl.read_parquet(f"*{tf}_variants_unpacked.parquet")
        combined_vars.write_parquet(f"{tf}_variants_unpacked_allmonths.parquet")
```


```python
! ls -l *unpacked_allmonths.parquet
```


```python
! gsutil -m cp *unpacked_allmonths.parquet $WORKSPACE_BUCKET/rcorty
```


```python
av = pl.read_parquet('AnnovarTxt_BioVU_Results_CHIPAnnotationandFiltering_variants_unpacked_allmonths.parquet')
```


```python
glimpse(av)
```


```python
# av.filter(pl.col('AD_2').eq(1)).select('AD_1', 'AD_2', 'AD_3')
```


```python
# av.select('AD_2').to_series().value_counts().sort('AD_2')
```


```python
av['source_file'].n_unique()
```


```python
with pl.Config(tbl_rows=20):
    print(av["Gene.refGene"].value_counts(sort=True))
```


```python
# with pl.Config(tbl_rows=20):
#     print(
#         av \
#         .filter(pl.col("depth_gt_15") == True) \
#         .filter(pl.col("second_ad_gt_2") == True) \
#         .filter(pl.col('both_strands') == True) \
#         ["Gene.refGene"] \
#         .value_counts(sort=True)
#     )
```


```python
wl = pl.read_parquet('WhitelistFilteredVariants_BioVU_Results_CHIPAnnotationandFiltering_variants_unpacked_allmonths.parquet')
```


```python
wl.select('AD_2').to_series().value_counts().sort('AD_2')
```


```python
wl['Sample'].n_unique()
```


```python
with pl.Config(tbl_rows=20):
    print(wl["Gene.refGene"].value_counts(sort=True))
```


```python
# wl \
# .filter(pl.col("depth_gt_15") == True) \
# .filter(pl.col("second_ad_gt_2") == True) \
# .filter(pl.col('both_strands') == True) \
# ["Gene.refGene"] \
# .value_counts(sort=True)
```


```python

```
