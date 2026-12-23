# 與 jaba.cond 核心內部工具的橋接層（保持單一事實來源，避免在 jaba.code 複製一份求值與圖輔助函數）

`%||%` <- function(a, b) if (is.null(a)) b else a

jc_internal <- function(name) getFromNamespace(name, "jaba.cond")

augmented_decls <- function(...) jc_internal("augmented_decls")(...)
cond_fun_env <- function(...) jc_internal("cond_fun_env")(...)
ecm_setup <- function(...) jc_internal("ecm_setup")(...)
elem_names <- function(...) jc_internal("elem_names")(...)
eval_env <- function(...) jc_internal("eval_env")(...)
is_ordinal_dist <- function(...) jc_internal("is_ordinal_dist")(...)
keep_seed <- function(expr) {
  ex <- substitute(expr)
  fn <- jc_internal("keep_seed")
  do.call(fn, list(ex), envir = parent.frame())
}
latent_elem <- function(...) jc_internal("latent_elem")(...)

code_graph_engine <- function(x, want) graph_engine(x, want)
code_graph_fit <- function(...) graph_fit(...)
code_rules_kind <- function(r) rules_kind(r)
