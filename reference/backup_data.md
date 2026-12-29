# Backup Data

Creates versioned backups of important data files.

## Usage

``` r
backup_data(source_path, backup_dir = NULL, max_backups = 5)
```

## Arguments

- source_path:

  Source file path

- backup_dir:

  Backup directory (NULL = same directory)

- max_backups:

  Maximum number of backups to keep

## Value

Backup file path (the file is copied to
`<base>_backup_<YYYYmmdd_HHMMSS>.<ext>`; older backups beyond
`max_backups` are deleted; errors if the source is missing).

## Usage note

Internal (not exported; reach it with `soilSIM:::backup_data()`). No
other function in the package calls it. Unlike
[`write_soil_data()`](https://jjmaynard.github.io/soilSIM/reference/write_soil_data.md)'s
single backup on overwrite, it keeps a rolling set of versioned backups.
