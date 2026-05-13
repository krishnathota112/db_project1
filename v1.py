#!/usr/bin/env python3
"""
Argo Bio-Profile Data Pipeline — SQL Server Version
======================================================
Downloads ALL Indian Ocean BGC-Argo NetCDF profiles from GDAC,
extracts biogeochemical variables, and loads them into MS SQL Server.
"""

import csv
import hashlib
import os
import re
import ssl
import time
import logging
import urllib.request
import urllib.error
import threading
from typing import Optional, List, Tuple, Dict
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import xarray as xr
import pyodbc  # Changed from mysql.connector to pyodbc

# Create an SSL context that does not verify certificates (needed for some networks)
_SSL_CTX = ssl.create_default_context()
_SSL_CTX.check_hostname = False
_SSL_CTX.verify_mode = ssl.CERT_NONE

# ═══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION
# ═══════════════════════════════════════════════════════════════════════════════

INDEX_FILE    = "argo_bio-profile_index.txt"   # the real GDAC index
DOWNLOADS_DIR = "downloads"
PROCESSED_FILE = "processed_original_argo.txt"
OCEAN_FILTER  = "I"          # Indian Ocean — column 5 (0-indexed: 4)

DB_SERVER   = r"localhost\SQLEXPRESS"
DB_NAME     = "ARGO"
DB_TABLE    = "original_Argo"

# ── SPEED CONFIGURATION ──
PARALLEL_DOWNLOADS = 10
MAX_RETRIES        = 5
RETRY_BASE_DELAY   = 2
DOWNLOAD_TIMEOUT   = 60
DB_INSERT_CHUNK    = 2000
COMMIT_EVERY       = 50
BATCH_SIZE         = 5000
PROGRESS_EVERY     = 100
MINI_BATCH_DELAY   = 0.1

# ═══════════════════════════════════════════════════════════════════════════════
# LOGGING
# ═══════════════════════════════════════════════════════════════════════════════
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-7s  %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler("argo_pipeline.log", mode="a", encoding="utf-8"),
    ],
)
log = logging.getLogger("argo_pipeline")
os.makedirs(DOWNLOADS_DIR, exist_ok=True)

# ═══════════════════════════════════════════════════════════════════════════════
# SCHEMA COLUMN MAP
# ═══════════════════════════════════════════════════════════════════════════════
COLUMN_MAP: List[Tuple[str, str, bool]] = [
    # ── PRESSURE ──
    ("PRESSURE",                      "PRES",                            False),
    ("PRESSURE_FLAG",                 "PRES_QC",                         True),
    ("PRESSURE_ADJ",                  "PRES_ADJUSTED",                   False),
    ("PRESSURE_ADJ_FLAG",             "PRES_ADJUSTED_QC",                True),
    # ── DOXY ──
    ("DOXY",                          "DOXY",                            False),
    ("DOXY_FLAG",                     "DOXY_QC",                         True),
    ("DOXY_ADJ",                      "DOXY_ADJUSTED",                   False),
    ("DOXY_ADJ_FLAG",                 "DOXY_ADJUSTED_QC",                True),
    # ── BBP ──
    ("BBP",                           "BBP",                             False),
    ("BBP_FLAG",                      "BBP_QC",                          True),
    ("BBP_ADJ",                       "BBP_ADJUSTED",                    False),
    ("BBP_ADJ_FLAG",                  "BBP_ADJUSTED_QC",                 True),
    # ── BBP470 ──
    ("BBP470",                        "BBP470",                          False),
    ("BBP470_FLAG",                   "BBP470_QC",                       True),
    ("BBP470_ADJ",                    "BBP470_ADJUSTED",                 False),
    ("BBP470_ADJ_FLAG",               "BBP470_ADJUSTED_QC",              True),
    # ── BBP532 ──
    ("BBP532",                        "BBP532",                          False),
    ("BBP532_FLAG",                   "BBP532_QC",                       True),
    ("BBP532_ADJ",                    "BBP532_ADJUSTED",                 False),
    ("BBP532_ADJ_FLAG",               "BBP532_ADJUSTED_QC",              True),
    # ── BBP700 ──
    ("BBP700",                        "BBP700",                          False),
    ("BBP700_FLAG",                   "BBP700_QC",                       True),
    ("BBP700_ADJ",                    "BBP700_ADJUSTED",                 False),
    ("BBP700_ADJ_FLAG",               "BBP700_ADJUSTED_QC",              True),
    # ── TURBIDITY — value only ──
    ("TURBIDITY",                     "TURBIDITY",                       False),
    # ── CP ──
    ("CP",                            "CP",                              False),
    ("CP_FLAG",                       "CP_QC",                           True),
    ("CP_ADJ",                        "CP_ADJUSTED",                     False),
    ("CP_ADJ_FLAG",                   "CP_ADJUSTED_QC",                  True),
    # ── CP660 ──
    ("CP660",                         "CP660",                           False),
    ("CP660_FLAG",                    "CP660_QC",                        True),
    ("CP660_ADJ",                     "CP660_ADJUSTED",                  False),
    ("CP660_ADJ_FLAG",                "CP660_ADJUSTED_QC",               True),
    # ── CHLA ──
    ("CHLA",                          "CHLA",                            False),
    ("CHLA_FLAG",                     "CHLA_QC",                         True),
    ("CHLA_ADJ",                      "CHLA_ADJUSTED",                   False),
    ("CHLA_ADJ_FLAG",                 "CHLA_ADJUSTED_QC",                True),
    # ── CDOM ──
    ("CDOM",                          "CDOM",                            False),
    ("CDOM_FLAG",                     "CDOM_QC",                         True),
    ("CDOM_ADJ",                      "CDOM_ADJUSTED",                   False),
    ("CDOM_ADJ_FLAG",                 "CDOM_ADJUSTED_QC",                True),
    # ── NITRATE ──
    ("NITRATE",                       "NITRATE",                         False),
    ("NITRATE_FLAG",                  "NITRATE_QC",                      True),
    ("NITRATE_ADJ",                   "NITRATE_ADJUSTED",                False),
    ("NITRATE_ADJ_FLAG",              "NITRATE_ADJUSTED_QC",             True),
    # ── BISULFIDE ──
    ("BISULFIDE",                     "BISULFIDE",                       False),
    ("BISULFIDE_FLAG",                "BISULFIDE_QC",                    True),
    ("BISULFIDE_ADJ",                 "BISULFIDE_ADJUSTED",              False),
    ("BISULFIDE_ADJ_FLAG",            "BISULFIDE_ADJUSTED_QC",           True),
    # ── PH_IN_SITU_TOTAL ──
    ("PH_IN_SITU_TOTAL",             "PH_IN_SITU_TOTAL",                False),
    ("PH_IN_SITU_TOTAL_FLAG",        "PH_IN_SITU_TOTAL_QC",             True),
    ("PH_IN_SITU_TOTAL_ADJ",         "PH_IN_SITU_TOTAL_ADJUSTED",       False),
    ("PH_IN_SITU_TOTAL_ADJ_FLAG",    "PH_IN_SITU_TOTAL_ADJUSTED_QC",    True),
    # ── DOWN_IRRADIANCE ──
    ("DOWN_IRRADIANCE",              "DOWN_IRRADIANCE",                  False),
    ("DOWN_IRRADIANCE_FLAG",         "DOWN_IRRADIANCE_QC",               True),
    ("DOWN_IRRADIANCE_ADJ",          "DOWN_IRRADIANCE_ADJUSTED",         False),
    ("DOWN_IRRADIANCE_ADJ_FLAG",     "DOWN_IRRADIANCE_ADJUSTED_QC",      True),
    # ── DOWN_IRRADIANCE380 ──
    ("DOWN_IRRADIANCE380",           "DOWN_IRRADIANCE380",               False),
    ("DOWN_IRRADIANCE380_FLAG",      "DOWN_IRRADIANCE380_QC",            True),
    ("DOWN_IRRADIANCE380_ADJ",       "DOWN_IRRADIANCE380_ADJUSTED",      False),
    ("DOWN_IRRADIANCE380_ADJ_FLAG",  "DOWN_IRRADIANCE380_ADJUSTED_QC",   True),
    # ── DOWN_IRRADIANCE412 ──
    ("DOWN_IRRADIANCE412",           "DOWN_IRRADIANCE412",               False),
    ("DOWN_IRRADIANCE412_FLAG",      "DOWN_IRRADIANCE412_QC",            True),
    ("DOWN_IRRADIANCE412_ADJ",       "DOWN_IRRADIANCE412_ADJUSTED",      False),
    ("DOWN_IRRADIANCE412_ADJ_FLAG",  "DOWN_IRRADIANCE412_ADJUSTED_QC",   True),
    # ── DOWN_IRRADIANCE443 ──
    ("DOWN_IRRADIANCE443",           "DOWN_IRRADIANCE443",               False),
    ("DOWN_IRRADIANCE443_FLAG",      "DOWN_IRRADIANCE443_QC",            True),
    ("DOWN_IRRADIANCE443_ADJ",       "DOWN_IRRADIANCE443_ADJUSTED",      False),
    ("DOWN_IRRADIANCE443_ADJ_FLAG",  "DOWN_IRRADIANCE443_ADJUSTED_QC",   True),
    # ── DOWN_IRRADIANCE490 ──
    ("DOWN_IRRADIANCE490",           "DOWN_IRRADIANCE490",               False),
    ("DOWN_IRRADIANCE490_FLAG",      "DOWN_IRRADIANCE490_QC",            True),
    ("DOWN_IRRADIANCE490_ADJ",       "DOWN_IRRADIANCE490_ADJUSTED",      False),
    ("DOWN_IRRADIANCE490_ADJ_FLAG",  "DOWN_IRRADIANCE490_ADJUSTED_QC",   True),
    # ── DOWN_IRRADIANCE555 ──
    ("DOWN_IRRADIANCE555",           "DOWN_IRRADIANCE555",               False),
    ("DOWN_IRRADIANCE555_FLAG",      "DOWN_IRRADIANCE555_QC",            True),
    ("DOWN_IRRADIANCE555_ADJ",       "DOWN_IRRADIANCE555_ADJUSTED",      False),
    ("DOWN_IRRADIANCE555_ADJ_FLAG",  "DOWN_IRRADIANCE555_ADJUSTED_QC",   True),
    # ── UP_RADIANCE ──
    ("UP_RADIANCE",                  "UP_RADIANCE",                      False),
    ("UP_RADIANCE_FLAG",             "UP_RADIANCE_QC",                   True),
    ("UP_RADIANCE_ADJ",              "UP_RADIANCE_ADJUSTED",             False),
    ("UP_RADIANCE_ADJ_FLAG",         "UP_RADIANCE_ADJUSTED_QC",          True),
    # ── UP_RADIANCE412 ──
    ("UP_RADIANCE412",               "UP_RADIANCE412",                   False),
    ("UP_RADIANCE412_FLAG",          "UP_RADIANCE412_QC",                True),
    ("UP_RADIANCE412_ADJ",           "UP_RADIANCE412_ADJUSTED",          False),
    ("UP_RADIANCE412_ADJ_FLAG",      "UP_RADIANCE412_ADJUSTED_QC",       True),
    # ── UP_RADIANCE443 ──
    ("UP_RADIANCE443",               "UP_RADIANCE443",                   False),
    ("UP_RADIANCE443_FLAG",          "UP_RADIANCE443_QC",                True),
    ("UP_RADIANCE443_ADJ",           "UP_RADIANCE443_ADJUSTED",          False),
    ("UP_RADIANCE443_ADJ_FLAG",      "UP_RADIANCE443_ADJUSTED_QC",       True),
    # ── UP_RADIANCE555 ──
    ("UP_RADIANCE555",               "UP_RADIANCE555",                   False),
    ("UP_RADIANCE555_FLAG",          "UP_RADIANCE555_QC",                True),
    ("UP_RADIANCE555_ADJ",           "UP_RADIANCE555_ADJUSTED",          False),
    ("UP_RADIANCE555_ADJ_FLAG",      "UP_RADIANCE555_ADJUSTED_QC",       True),
    # ── DOWNWELLING_PAR — NON-STANDARD ORDER: ADJ_FLAG before ADJ ──
    ("DOWNWELLING_PAR",              "DOWNWELLING_PAR",                  False),
    ("DOWNWELLING_PAR_FLAG",         "DOWNWELLING_PAR_QC",               True),
    ("DOWNWELLING_PAR_ADJ_FLAG",     "DOWNWELLING_PAR_ADJUSTED_QC",      True),   # ADJ_FLAG first!
    ("DOWNWELLING_PAR_ADJ",          "DOWNWELLING_PAR_ADJUSTED",         False),  # ADJ second!
]

# ═══════════════════════════════════════════════════════════════════════════════
# DERIVED SQL
# ═══════════════════════════════════════════════════════════════════════════════
DB_COLUMNS: List[str] = ["ARGO_OBSERVATION_ID"] + [col for col, _, _ in COLUMN_MAP]
_col_str      = ", ".join(DB_COLUMNS)
_placeholders = ", ".join(["?"] * len(DB_COLUMNS)) # Changed %s to ? for SQL Server

INSERT_SQL    = (
    f"INSERT INTO {DB_TABLE} ({_col_str}) VALUES ({_placeholders})"
)

NUM_COLUMNS = len(DB_COLUMNS)  # 98
log.info("Schema: %d columns | Target table: %s.%s", NUM_COLUMNS, DB_NAME, DB_TABLE)

_processed_lock = threading.Lock()


# ═══════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════════════

def _get_float(arr, prof_idx: int, level_idx: int) -> Optional[float]:
    """Extract a numeric value from a 2D array; returns None for NaN/missing."""
    if arr is None:
        return None
    try:
        v = float(arr[prof_idx, level_idx])
        if np.isnan(v) or np.isinf(v):
            return None
        return round(v, 6)
    except (IndexError, TypeError, ValueError):
        return None


def _get_qc_float(arr, prof_idx: int, level_idx: int) -> Optional[float]:
    """
    Extract a QC flag as FLOAT. QC values are stored as bytes/chars in NetCDF.
    """
    if arr is None:
        return None
    try:
        v = arr[prof_idx, level_idx]
        # Decode bytes → string safely, replacing any non-ASCII
        if isinstance(v, (bytes, np.bytes_)):
            v = v.decode("ascii", errors="replace")
        else:
            v = str(v)
        # Strip whitespace and null bytes
        v = v.strip().replace("\x00", "").replace("\ufffd", "")
        if not v or v == " ":
            return None
        return float(v)
    except (IndexError, TypeError, ValueError):
        return None


def _decode_bytes(raw) -> str:
    """Decode numpy bytes/strings to clean Python str."""
    if isinstance(raw, (bytes, np.bytes_)):
        return raw.decode("ascii", errors="replace").strip().replace("\x00", "")
    s = str(raw).strip()
    if s.startswith("b'") and s.endswith("'"):
        return s[2:-1].strip()
    if s.startswith('b"') and s.endswith('"'):
        return s[2:-1].strip()
    return s.replace("\x00", "")


def _safe_remove(path: str) -> None:
    """Remove a file if it exists, silently ignore errors."""
    try:
        if os.path.exists(path):
            os.remove(path)
    except OSError:
        pass


# ═══════════════════════════════════════════════════════════════════════════════
# RESUME TRACKING
# ═══════════════════════════════════════════════════════════════════════════════

def load_processed() -> set:
    if not os.path.exists(PROCESSED_FILE):
        return set()
    with open(PROCESSED_FILE, "r", encoding="utf-8") as f:
        return {line.strip() for line in f if line.strip()}


def mark_processed(file_path: str) -> None:
    with _processed_lock:
        with open(PROCESSED_FILE, "a", encoding="utf-8") as f:
            f.write(file_path + "\n")


# ═══════════════════════════════════════════════════════════════════════════════
# FILE LIST PARSING
# ═══════════════════════════════════════════════════════════════════════════════

def parse_filtered_nc_file(filepath: str = INDEX_FILE, ocean: str = OCEAN_FILTER) -> List[str]:
    """
    Parse the real GDAC bio-profile index CSV.
    We keep only rows where ocean == OCEAN_FILTER ('I' for Indian Ocean).
    """
    if not os.path.exists(filepath):
        log.info("Index file not found locally. Downloading from GDAC...")
        index_url = "https://data-argo.ifremer.fr/argo_bio-profile_index.txt"
        try:
            req = urllib.request.Request(index_url, headers={"User-Agent": "ArgoDownloader/5.0"})
            with urllib.request.urlopen(req, timeout=120, context=_SSL_CTX) as resp:
                data = resp.read()
            with open(filepath, "wb") as fp:
                fp.write(data)
            log.info("Downloaded index file: %s (%.1f MB)", filepath, len(data) / 1e6)
        except Exception as exc:
            raise FileNotFoundError(
                f"Could not download index file: {exc}\n"
                f"Please download manually from: {index_url}"
            )

    file_paths = []
    seen = set()
    header_found = False
    ocean_col_idx = 4
    file_col_idx  = 0

    with open(filepath, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\r\n")

            if line.startswith("#"):
                continue

            if not header_found:
                cols = line.split(",")
                if "file" in cols and "ocean" in cols:
                    file_col_idx  = cols.index("file")
                    ocean_col_idx = cols.index("ocean")
                header_found = True
                continue

            if not line:
                continue

            parts = line.split(",")
            if len(parts) <= max(file_col_idx, ocean_col_idx):
                continue

            if parts[ocean_col_idx].strip() != ocean:
                continue

            file_path = parts[file_col_idx].strip()
            if file_path and file_path.endswith(".nc") and file_path not in seen:
                seen.add(file_path)
                file_paths.append(file_path)

    log.info(
        "Parsed %d unique Indian Ocean (%s) .nc file paths from %s",
        len(file_paths), ocean, filepath
    )
    return file_paths


# ═══════════════════════════════════════════════════════════════════════════════
# FILE DOWNLOAD — PARALLEL
# ═══════════════════════════════════════════════════════════════════════════════

def _unique_local_name(file_path: str) -> str:
    basename = os.path.basename(file_path.replace("\\", "/"))
    stem, ext = os.path.splitext(basename)
    path_hash = hashlib.md5(file_path.encode()).hexdigest()[:6]
    return f"{stem}__{path_hash}{ext}"


def download_file(file_path: str) -> Optional[str]:
    """Download a single .nc file from GDAC with exponential backoff retry."""
    local_name = _unique_local_name(file_path)
    local_path = os.path.join(DOWNLOADS_DIR, local_name)

    if os.path.exists(local_path) and os.path.getsize(local_path) > 100:
        return local_path

    _safe_remove(local_path)

    url = f"https://data-argo.ifremer.fr/dac/{file_path}"
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "ArgoDownloader/5.0"})
            with urllib.request.urlopen(req, timeout=DOWNLOAD_TIMEOUT, context=_SSL_CTX) as resp:
                data = resp.read()
            if len(data) < 100:
                log.warning("  DL %s: too small (%d bytes), skipping", local_name, len(data))
                return None
            with open(local_path, "wb") as fp:
                fp.write(data)
            if os.path.exists(local_path) and os.path.getsize(local_path) > 100:
                return local_path
            _safe_remove(local_path)
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                log.warning("  DL 404 %s: not found on GDAC (skip)", local_name)
                return None
            delay = RETRY_BASE_DELAY * (2 ** (attempt - 1))
            if attempt < MAX_RETRIES:
                time.sleep(delay)
            else:
                log.warning("  DL FAIL %s after %d attempts: %s", local_name, MAX_RETRIES, str(exc)[:80])
        except Exception as exc:
            delay = RETRY_BASE_DELAY * (2 ** (attempt - 1))
            if attempt < MAX_RETRIES:
                time.sleep(delay)
            else:
                log.warning("  DL FAIL %s after %d attempts: %s", local_name, MAX_RETRIES, str(exc)[:80])
    return None


def download_batch(file_paths: List[str]) -> Dict[str, Optional[str]]:
    results = {}
    with ThreadPoolExecutor(max_workers=PARALLEL_DOWNLOADS) as executor:
        future_to_path = {executor.submit(download_file, fp): fp for fp in file_paths}
        for future in as_completed(future_to_path):
            fp = future_to_path[future]
            try:
                results[fp] = future.result()
            except Exception:
                results[fp] = None
    time.sleep(MINI_BATCH_DELAY)
    return results


# ═══════════════════════════════════════════════════════════════════════════════
# DATA EXTRACTION FROM NetCDF
# ═══════════════════════════════════════════════════════════════════════════════

def extract_rows(nc_path: str) -> List[tuple]:
    try:
        ds = xr.open_dataset(nc_path)
    except Exception as exc:
        log.warning("  CORRUPT file %s: %s", os.path.basename(nc_path), exc)
        return []

    try:
        if "PRES" not in ds:
            log.debug("  No PRES in %s — skipping", os.path.basename(nc_path))
            return []

        n_prof   = ds.sizes.get("N_PROF", 0)
        n_levels = ds.sizes.get("N_LEVELS", 0)
        if n_prof == 0 or n_levels == 0:
            return []

        file_stem = os.path.splitext(os.path.basename(nc_path))[0]

        nc_arrays: dict = {}
        needed_vars = {nc_var for _, nc_var, _ in COLUMN_MAP}
        for var_name in needed_vars | {"PLATFORM_NUMBER", "CYCLE_NUMBER"}:
            if var_name in ds:
                try:
                    nc_arrays[var_name] = ds[var_name].values
                except Exception:
                    nc_arrays[var_name] = None
            else:
                nc_arrays[var_name] = None

        rows: List[tuple] = []

        for p in range(n_prof):
            try:
                plat_raw = nc_arrays["PLATFORM_NUMBER"]
                if plat_raw is not None:
                    platform = _decode_bytes(plat_raw[p])
                else:
                    platform = "UNKNOWN"
            except Exception:
                platform = "UNKNOWN"

            try:
                cycle_arr = nc_arrays["CYCLE_NUMBER"]
                cycle = str(int(cycle_arr[p])) if cycle_arr is not None else "0"
            except Exception:
                cycle = "0"

            for lv in range(n_levels):
                pres_val = _get_float(nc_arrays.get("PRES"), p, lv)
                if pres_val is None:
                    continue

                # Include depth level index so each measurement row has a unique ID
                obs_id = f"{platform}_{cycle}_{p}_{lv}_{file_stem}"
                row_values: list = [obs_id]

                for db_col, nc_var, is_qc in COLUMN_MAP:
                    arr = nc_arrays.get(nc_var)
                    if is_qc:
                        row_values.append(_get_qc_float(arr, p, lv))
                    else:
                        row_values.append(_get_float(arr, p, lv))

                if len(row_values) != NUM_COLUMNS:
                    log.error("  Row column mismatch: got %d, expected %d — skipping",
                              len(row_values), NUM_COLUMNS)
                    continue

                rows.append(tuple(row_values))

        return rows

    finally:
        ds.close()


# ═══════════════════════════════════════════════════════════════════════════════
# DATABASE OPERATIONS
# ═══════════════════════════════════════════════════════════════════════════════

def get_db_connection():
    """Connect to MS SQL Server using pyodbc."""
    # Attempt to use the default ODBC Driver 17 for SQL Server. 
    # If users have a different driver, they might need to change this string.
    conn_str = (
        f"DRIVER={{ODBC Driver 17 for SQL Server}};"
        f"SERVER={DB_SERVER};"
        f"DATABASE={DB_NAME};"
        f"Trusted_Connection=yes;"
    )
    return pyodbc.connect(conn_str, timeout=30, autocommit=False)

def create_table_if_not_exists() -> bool:
    """Creates the table with IGNORE_DUP_KEY on the primary key to handle re-runs safely."""
    cols = ["ARGO_OBSERVATION_ID VARCHAR(255) PRIMARY KEY WITH (IGNORE_DUP_KEY = ON)"]
    for col, _, _ in COLUMN_MAP:
        cols.append(f"{col} FLOAT")
        
    create_sql = f"""
    IF NOT EXISTS (SELECT * FROM sys.objects WHERE object_id = OBJECT_ID(N'[dbo].[{DB_TABLE}]') AND type in (N'U'))
    BEGIN
        CREATE TABLE [dbo].[{DB_TABLE}] (
            {', '.join(cols)}
        )
    END
    """
    try:
        conn = get_db_connection()
        cursor = conn.cursor()
        cursor.execute(create_sql)
        conn.commit()
        cursor.close()
        conn.close()
        log.info("Table '%s' is ready (created if not existed).", DB_TABLE)
        return True
    except Exception as exc:
        log.error("Table creation failed: %s", exc)
        return False

def test_db_connection() -> bool:
    try:
        conn = get_db_connection()
        conn.close()
        log.info("Database connection OK")
        return True
    except Exception as exc:
        log.error("Database connection FAILED: %s", exc)
        return False


def verify_table_columns() -> bool:
    try:
        conn = get_db_connection()
        cursor = conn.cursor()
        cursor.execute(f"SELECT COLUMN_NAME FROM INFORMATION_SCHEMA.COLUMNS WHERE TABLE_NAME = '{DB_TABLE}'")
        actual_cols = [row[0] for row in cursor.fetchall()]
        cursor.close()
        conn.close()

        actual_set  = set(actual_cols)
        expected_set = set(DB_COLUMNS)
        missing = expected_set - actual_set
        extra   = actual_set - expected_set

        if missing:
            log.error("MISSING columns in table: %s", missing)
            return False
        if extra:
            log.warning("Extra columns in table (ignored): %s", extra)

        log.info("Table column verification passed (%d columns)", len(actual_cols))
        return True
    except Exception as exc:
        log.error("Table verification failed: %s", exc)
        return False


def insert_rows_to_db(conn, cursor, rows: List[tuple]) -> int:
    """
    Insert rows into SQL Server using chunked executemany.
    """
    if not rows:
        return 0

    total = 0
    for i in range(0, len(rows), DB_INSERT_CHUNK):
        chunk = rows[i: i + DB_INSERT_CHUNK]
        try:
            cursor.executemany(INSERT_SQL, chunk)
            total += cursor.rowcount
        except pyodbc.Error:
            # Row-by-row fallback for any problem chunks
            for row in chunk:
                try:
                    cursor.execute(INSERT_SQL, row)
                    total += cursor.rowcount
                except pyodbc.Error:
                    pass
    return total


# ═══════════════════════════════════════════════════════════════════════════════
# MAIN PROCESSING
# ═══════════════════════════════════════════════════════════════════════════════

def process_batch(file_list: List[str], batch_num: int, total_batches: int) -> Tuple[int, int, int, int]:
    total       = len(file_list)
    success     = 0
    dl_failed   = 0
    skipped     = 0
    total_rows  = 0
    files_since_commit = 0

    log.info("━━━ Batch %d/%d: Processing %d files ━━━", batch_num, total_batches, total)

    conn   = get_db_connection()
    cursor = conn.cursor()

    DOWNLOAD_BATCH = PARALLEL_DOWNLOADS * 3
    file_idx = 0

    def _reconnect():
        nonlocal files_since_commit
        try:
            cursor.close()
        except Exception:
            pass
        try:
            conn.close()
        except Exception:
            pass
        new_conn   = get_db_connection()
        new_cursor = new_conn.cursor()
        files_since_commit = 0
        log.info("  DB reconnected OK")
        return new_conn, new_cursor

    try:
        while file_idx < total:
            batch_end   = min(file_idx + DOWNLOAD_BATCH, total)
            batch_paths = file_list[file_idx:batch_end]

            dl_results = download_batch(batch_paths)

            for fp in batch_paths:
                filename   = os.path.basename(fp)
                local_path = dl_results.get(fp)

                if local_path is None:
                    dl_failed += 1
                    file_idx  += 1
                    continue

                if not os.path.exists(local_path):
                    dl_failed += 1
                    log.warning("  File missing after download: %s", filename)
                    file_idx  += 1
                    continue

                rows = extract_rows(local_path)
                if not rows:
                    skipped += 1
                    _safe_remove(local_path)
                    mark_processed(fp)
                    file_idx += 1
                    continue

                try:
                    affected = insert_rows_to_db(conn, cursor, rows)
                    # For pyodbc executemany, rowcount is sometimes -1, we can just assume len(rows) if no exception
                    affected_count = affected if affected > 0 else len(rows)
                    
                    files_since_commit += 1

                    if files_since_commit >= COMMIT_EVERY:
                        conn.commit()
                        files_since_commit = 0

                    total_rows += affected_count
                    success    += 1

                    if success % PROGRESS_EVERY == 0:
                        log.info("  [Batch %d] OK %d | FAIL %d | SKIP %d | rows %d | %s",
                                 batch_num, success, dl_failed, skipped, total_rows, filename)

                except pyodbc.Error as exc:
                    log.error("  DB error for %s: %s", filename, exc)
                    try:
                        conn.rollback()
                    except Exception:
                        pass
                    try:
                        conn, cursor = _reconnect()
                    except Exception as re_exc:
                        log.error("  Reconnect FAILED: %s — aborting batch", re_exc)
                        return success, dl_failed, skipped, total_rows
                    dl_failed += 1

                _safe_remove(local_path)
                mark_processed(fp)
                file_idx += 1

        try:
            conn.commit()
        except Exception:
            pass

    finally:
        try:
            cursor.close()
            conn.close()
        except Exception:
            pass

    log.info("━━━ Batch %d/%d done — OK %d | FAIL %d | SKIP %d | rows %d ━━━",
             batch_num, total_batches, success, dl_failed, skipped, total_rows)

    return success, dl_failed, skipped, total_rows


# ═══════════════════════════════════════════════════════════════════════════════
# MAIN ENTRY POINT
# ═══════════════════════════════════════════════════════════════════════════════

def main():
    start_time = time.time()

    log.info("=" * 70)
    log.info("ARGO BIO-PROFILE PIPELINE — Indian Ocean → %s.%s (SQL Server)", DB_NAME, DB_TABLE)
    log.info("=" * 70)
    log.info("Index file   : %s", INDEX_FILE)
    log.info("Ocean filter : %s (Indian Ocean)", OCEAN_FILTER)
    log.info("Columns      : %d (1 ID + %d data)", NUM_COLUMNS, NUM_COLUMNS - 1)
    log.info("Parallel DL  : %d | Batch: %d | Commit every: %d files",
             PARALLEL_DOWNLOADS, BATCH_SIZE, COMMIT_EVERY)

    if not test_db_connection():
        log.error("Cannot connect to SQL Server. Exiting.")
        return

    # Automatically create the table if it does not exist
    if not create_table_if_not_exists():
        log.error("Failed to create the table structure. Exiting.")
        return

    if not verify_table_columns():
        log.error("Table column verification failed. Exiting.")
        return

    log.info("Parsing file list from %s ...", INDEX_FILE)
    try:
        file_list = parse_filtered_nc_file()
    except Exception as exc:
        log.error("Failed to parse index file: %s", exc)
        return

    if not file_list:
        log.warning("No Indian Ocean .nc file paths found in %s. Exiting.", INDEX_FILE)
        return

    log.info("Found %d Indian Ocean .nc files", len(file_list))

    already_done = load_processed()
    if already_done:
        before    = len(file_list)
        file_list = [f for f in file_list if f not in already_done]
        log.info("Resume: skipping %d already processed (%d remaining)",
                 before - len(file_list), len(file_list))

    if not file_list:
        log.info("All files already processed. Nothing to do.")
        return

    num_batches = (len(file_list) + BATCH_SIZE - 1) // BATCH_SIZE
    log.info("Starting: %d files | %d batches of up to %d",
             len(file_list), num_batches, BATCH_SIZE)

    gs = gf = gsk = gr = 0
    for bn in range(num_batches):
        batch = file_list[bn * BATCH_SIZE : (bn + 1) * BATCH_SIZE]
        s, f, sk, r = process_batch(batch, bn + 1, num_batches)
        gs += s; gf += f; gsk += sk; gr += r

        elapsed    = time.time() - start_time
        files_done = gs + gf + gsk
        if files_done > 0:
            rate      = files_done / elapsed
            remaining = len(file_list) - files_done
            eta_hrs   = (remaining / rate) / 3600 if rate > 0 else 0
            log.info("  ⏱ Elapsed: %.1f min | Speed: %.1f files/sec | ETA: %.1f hours",
                     elapsed / 60, rate, eta_hrs)

    # Final DB verification
    try:
        conn   = get_db_connection()
        cursor = conn.cursor()
        cursor.execute(
            f"SELECT COUNT(DISTINCT SUBSTRING(ARGO_OBSERVATION_ID, 1, CHARINDEX('_', ARGO_OBSERVATION_ID, CHARINDEX('_', ARGO_OBSERVATION_ID) + 1) - 1)) FROM {DB_TABLE}"
        )
        db_files = cursor.fetchone()[0]
        cursor.execute(f"SELECT COUNT(*) FROM {DB_TABLE}")
        db_rows = cursor.fetchone()[0]
        cursor.close()
        conn.close()
        log.info("")
        log.info("═══ DATABASE VERIFICATION ═══")
        log.info("  Distinct floats in DB approx : %d", db_files)
        log.info("  Total data rows in DB        : %d", db_rows)
    except Exception as exc:
        log.warning("DB verification query failed: %s", exc)

    elapsed = time.time() - start_time
    log.info("")
    log.info("=" * 70)
    log.info("FINAL SUMMARY")
    log.info("=" * 70)
    log.info("  Files processed successfully : %d", gs)
    log.info("  Download failures            : %d", gf)
    log.info("  Skipped (no data/corrupt)    : %d", gsk)
    log.info("  Total rows inserted          : %d", gr)
    log.info("  Target table                 : %s.%s", DB_NAME, DB_TABLE)
    log.info("  Time elapsed                 : %.1f min (%.1f hours)", elapsed / 60, elapsed / 3600)
    log.info("  Speed                        : %.1f files/sec", (gs + gf + gsk) / max(elapsed, 1))
    log.info("=" * 70)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        log.warning("Interrupted by user (Ctrl+C)")
    except Exception as exc:
        log.error("Fatal error: %s", exc, exc_info=True)