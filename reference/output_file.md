# Path of a plot file, creating its folder

Internal helper: pipeML writes files only when the user asks for them
(`output_dir` or `output_dir`), and creates `output_dir` only then
(before 2026-12-07, `Results/` was created in the working directory when
the package was loaded).

## Usage

``` r
output_file(output_dir, name)
```

## Arguments

- output_dir:

  Folder of the file.

- name:

  File name.

## Value

The path of the file.
