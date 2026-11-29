"""Zero-row metadata schema inspector for MIMIC-IV and eICU-CRD.

Privacy & PhysioNet DUA Guarantees:
1. Reads database locations/URIs strictly from `.env` (no hardcoded paths).
2. Executes ONLY `DESCRIBE` (DuckDB) or `information_schema.columns` (PostgreSQL).
3. Never fetches data rows, row counts, sample values, extrema, or patient IDs.
4. Emits sanitized table/column/type inventory to `outputs/aggregates/schema_inventory.json`
   and prints only aggregate table/column counts to stdout.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

import duckdb
from dotenv import dotenv_values

SUPPORTED_FILE_SUFFIXES = (".parquet", ".csv.gz", ".csv")
IGNORED_FILENAMES = {
    "license.txt",
    "sha256sums.txt",
    "changelog.txt",
    "readme.md",
    "readme.txt",
}


def _strip_table_stem(file_path: Path) -> tuple[str, str]:
    """Return `(table_name, file_format)` for supported tabular files."""
    name_lower = file_path.name.lower()
    if name_lower in IGNORED_FILENAMES or name_lower.startswith("."):
        return "", ""
    if name_lower.endswith(".csv.gz"):
        return file_path.name[:-7], "csv.gz"
    if name_lower.endswith(".csv"):
        return file_path.name[:-4], "csv"
    if name_lower.endswith(".parquet"):
        return file_path.name[:-8], "parquet"
    return "", ""


def _discover_tabular_files(root_dir: Path, expected_subdirs: tuple[str, ...] = ()) -> list[tuple[str, str, str, Path]]:
    """Discover `(module_name, table_name, file_format, path)` under `root_dir` without reading contents."""
    if not root_dir.exists():
        raise FileNotFoundError(f"Configured database directory does not exist: {root_dir.name}")

    discovered: list[tuple[str, str, str, Path]] = []

    if expected_subdirs and any((root_dir / sub).is_dir() for sub in expected_subdirs):
        for sub in expected_subdirs:
            sub_path = root_dir / sub
            if not sub_path.is_dir():
                continue
            for entry in sorted(sub_path.iterdir(), key=lambda p: p.name.lower()):
                if entry.is_file():
                    table_name, fmt = _strip_table_stem(entry)
                    if table_name:
                        discovered.append((sub, table_name, fmt, entry))
    else:
        for entry in sorted(root_dir.iterdir(), key=lambda p: p.name.lower()):
            if entry.is_file():
                table_name, fmt = _strip_table_stem(entry)
                if table_name:
                    discovered.append(("core", table_name, fmt, entry))

    return discovered


def _describe_file_duckdb(con: duckdb.DuckDBPyConnection, file_path: Path, file_format: str) -> list[dict[str, Any]]:
    """Extract ONLY column names, types, and nullability via DuckDB `DESCRIBE`."""
    escaped_path = str(file_path).replace("'", "''")
    if file_format == "parquet":
        sql = f"DESCRIBE SELECT * FROM read_parquet('{escaped_path}')"
    elif file_format in {"csv", "csv.gz"}:
        # `DESCRIBE` invokes header/type inference only; zero data rows are materialized or returned.
        sql = (
            f"DESCRIBE SELECT * FROM read_csv_auto('{escaped_path}', "
            "header=true, sample_size=64, ignore_errors=true)"
        )
    else:
        raise ValueError(f"Unsupported tabular file format: {file_format}")

    if not sql.startswith("DESCRIBE "):
        raise RuntimeError("Privacy violation guard: DuckDB schema inspection must strictly use DESCRIBE.")

    rows = con.execute(sql).fetchall()
    columns: list[dict[str, Any]] = []
    for row in rows:
        columns.append(
            {
                "name": str(row[0]),
                "dtype": str(row[1]),
                "nullable": str(row[2]).upper() == "YES",
            }
        )
    return columns


def _inspect_duckdb_directory(
    con: duckdb.DuckDBPyConnection,
    root_dir: Path,
    expected_subdirs: tuple[str, ...] = (),
) -> dict[str, Any]:
    """Inspect all tables in a local directory using DuckDB zero-row `DESCRIBE`."""
    files = _discover_tabular_files(root_dir, expected_subdirs=expected_subdirs)
    tables: list[dict[str, Any]] = []
    total_columns = 0

    for module_name, table_name, fmt, path in files:
        cols = _describe_file_duckdb(con, path, fmt)
        total_columns += len(cols)
        tables.append(
            {
                "module": module_name,
                "table_name": table_name,
                "format": fmt,
                "column_count": len(cols),
                "columns": cols,
            }
        )

    return {
        "table_count": len(tables),
        "total_column_count": total_columns,
        "tables": tables,
    }


def _inspect_postgres_uri(pg_uri: str) -> dict[str, Any]:
    """Inspect PostgreSQL schema strictly via `information_schema.columns` (zero table scans)."""
    try:
        import psycopg  # type: ignore[import-not-found]

        conn_ctx = psycopg.connect(pg_uri)
    except ImportError:
        try:
            import psycopg2  # type: ignore[import-not-found]

            conn_ctx = psycopg2.connect(pg_uri)
        except ImportError as exc:
            raise RuntimeError(
                "PostgreSQL backend requires `psycopg` or `psycopg2` to be installed."
            ) from exc

    query = """
        SELECT table_schema, table_name, column_name, data_type, is_nullable
        FROM information_schema.columns
        WHERE table_schema NOT IN ('pg_catalog', 'information_schema')
        ORDER BY table_schema, table_name, ordinal_position;
    """
    grouped: dict[tuple[str, str], list[dict[str, Any]]] = {}
    with conn_ctx as conn:
        with conn.cursor() as cur:
            cur.execute(query)
            for schema_name, table_name, col_name, dtype, is_nullable in cur.fetchall():
                key = (str(schema_name), str(table_name))
                grouped.setdefault(key, []).append(
                    {
                        "name": str(col_name),
                        "dtype": str(dtype),
                        "nullable": str(is_nullable).upper() == "YES",
                    }
                )

    tables: list[dict[str, Any]] = []
    total_columns = 0
    for (schema_name, table_name), cols in grouped.items():
        total_columns += len(cols)
        tables.append(
            {
                "module": schema_name,
                "table_name": table_name,
                "format": "postgres_table",
                "column_count": len(cols),
                "columns": cols,
            }
        )

    return {
        "table_count": len(tables),
        "total_column_count": total_columns,
        "tables": tables,
    }


def _assert_metadata_only_payload(payload: dict[str, Any]) -> None:
    """Defensive audit ensuring no forbidden sample/extrema keys exist in output."""
    forbidden_keys = {"min", "max", "sample", "samples", "example", "rows", "row_count", "subject_id_list"}

    def _walk(node: Any) -> None:
        if isinstance(node, dict):
            overlap = forbidden_keys.intersection(node.keys())
            if overlap:
                raise RuntimeError(f"Privacy guard blocked forbidden metadata keys: {sorted(overlap)}")
            for val in node.values():
                _walk(val)
        elif isinstance(node, list):
            for item in node:
                _walk(item)

    _walk(payload)


def inspect_all_schemas(
    env_file: str | Path = ".env",
    output_path: str | Path = "outputs/aggregates/schema_inventory.json",
) -> dict[str, Any]:
    """Read `.env` database configuration and export zero-row schema inventory JSON."""
    env_path = Path(env_file)
    if not env_path.exists():
        raise FileNotFoundError(f"Environment configuration file not found: {env_path}")

    cfg = {k: (v.strip() if isinstance(v, str) else "") for k, v in dotenv_values(env_path).items()}
    backend = (cfg.get("DATA_BACKEND") or "duckdb").split("#")[0].strip().lower()

    if backend == "duckdb":
        mimic_dir_raw = (cfg.get("MIMIC_DIR") or "").split("#")[0].strip()
        eicu_dir_raw = (cfg.get("EICU_DIR") or "").split("#")[0].strip()
        if not mimic_dir_raw or not eicu_dir_raw:
            raise ValueError("`MIMIC_DIR` and `EICU_DIR` must be set in `.env` when `DATA_BACKEND=duckdb`.")

        con = duckdb.connect(database=":memory:")
        try:
            mimic_info = _inspect_duckdb_directory(
                con, Path(mimic_dir_raw), expected_subdirs=("hosp", "icu")
            )
            eicu_info = _inspect_duckdb_directory(con, Path(eicu_dir_raw))
        finally:
            con.close()
    elif backend == "postgres":
        mimic_uri = (cfg.get("MIMIC_PG_URI") or "").split("#")[0].strip()
        eicu_uri = (cfg.get("EICU_PG_URI") or "").split("#")[0].strip()
        if not mimic_uri or not eicu_uri:
            raise ValueError(
                "`MIMIC_PG_URI` and `EICU_PG_URI` must be set in `.env` when `DATA_BACKEND=postgres`."
            )
        mimic_info = _inspect_postgres_uri(mimic_uri)
        eicu_info = _inspect_postgres_uri(eicu_uri)
    else:
        raise ValueError(f"Unsupported DATA_BACKEND='{backend}'. Expected 'duckdb' or 'postgres'.")

    inventory: dict[str, Any] = {
        "schema_version": "1.0.0",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "backend": backend,
        "privacy_mode": "metadata_only_zero_row_scan",
        "databases": {
            "mimic_iv": mimic_info,
            "eicu_crd": eicu_info,
        },
    }
    _assert_metadata_only_payload(inventory)

    out_file = Path(output_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out_file.write_text(json.dumps(inventory, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Sanitized stdout summary: strictly table & column counts, never patient rows or IDs.
    print(
        "[SchemaInspector] Completed zero-row metadata scan "
        f"(backend={backend}): "
        f"MIMIC-IV tables={mimic_info['table_count']}, columns={mimic_info['total_column_count']}; "
        f"eICU-CRD tables={eicu_info['table_count']}, columns={eicu_info['total_column_count']}."
    )
    return inventory


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Inspect MIMIC-IV and eICU-CRD table/column schemas without reading patient rows."
    )
    parser.add_argument("--env-file", default=".env", help="Path to .env configuration file.")
    parser.add_argument(
        "--output",
        default="outputs/aggregates/schema_inventory.json",
        help="Output path for sanitized schema inventory JSON.",
    )
    args = parser.parse_args()
    inspect_all_schemas(env_file=args.env_file, output_path=args.output)


if __name__ == "__main__":
    main()
