# Helpers of the deprecated functions

`name_args()` names the positional arguments of a call with the argument
names of the old function; `translate_old_args()` translates the old
arguments into those of pipeML 0.0.3 (see `?pipeML-deprecated`);
`with_old_seed()` evaluates a call inside
[`withr::with_seed()`](https://withr.r-lib.org/reference/with_seed.html)
when a seed was given; `old_train_models()` and
`old_train_and_predict()` run the old functions.

## Usage

``` r
name_args(args, old_names)

translate_old_args(args)

with_old_seed(seed, code)

old_train_models(args)

old_train_and_predict(args)
```

## Arguments

- args:

  List of the arguments of the call.

- old_names:

  Argument names of the old function, in their order.

- seed:

  A seed, or `NULL`.

- code:

  Code to evaluate.

## Value

`name_args()`: `args`, named. `translate_old_args()`: a list with `args`
and `seed`, and `output_dir`.
