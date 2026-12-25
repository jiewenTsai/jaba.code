# CAVI / CVB 程式碼產生器：從因子圖與規則產生可讀、可獨立執行的純 R 變分推論程式
# 支援 normal（gauss / logit / probit 子宣告）、gamma、invgamma 區塊，與選配的 quadrature() 格點消去（CVB）。

code_cavi <- function(cm, plan, name = NULL, n_nodes = NULL, g = NULL, rules = NULL) {
  act_of <- function(v) if (is.null(rules)) "cavi" else rules$nodes$act[match(v, rules$nodes$node)]
  summed <- if (!is.null(rules)) rules$nodes$node[rules$nodes$act == "sum out"] else character()
  collapse <- length(summed) > 0L
  latent <- if (collapse) summed[1L] else NULL

  if (collapse) {
    if (length(summed) != 1L) code_stop("CVB code generation supports one summed-out quadrature() variable")
    setup <- ecm_setup(cm, plan, prior = "map", n_nodes = n_nodes)
    if (isTRUE(setup$discrete) || isTRUE(setup$joint) || !is.null(setup$bifactor) || !is.null(setup$unit_elems) || isTRUE(setup$prior_varies)) {
      code_stop("CVB code generation requires one 1D constant-prior quadrature() variable")
    }
    est <- setup$params
  } else {
    setup <- list(latent = NULL, weighted_decls = integer(), params = names(plan))
    est <- names(plan)
  }

  if (!is.null(rules)) {
    ord <- intersect(rules$nodes$node, est)
    est <- c(ord, setdiff(est, ord))
  }
  blocks <- plan[est]
  for (v in est) {
    b <- blocks[[v]]
    if (!b$update %in% c("normal", "gamma", "invgamma")) {
      code_stop("CAVI/CVB code generation supports normal, gamma and invgamma blocks (`%s` is %s)", v, b$update)
    }
    if (b$update == "normal" && any(is.finite(b$support))) {
      code_stop("truncated normal block `%s` in CAVI/CVB", v)
    }
  }

  name <- name %||% if (collapse) "cvb_fit" else "cavi_fit"
  data_names <- ls(cm$input_env)
  msg_of <- code_lookup(cm, g)
  used_data <- character()
  note <- function(e, par = FALSE) {
    used_data <<- union(used_data, intersect(all.vars(e), data_names))
    if (par) code_par(e) else code_text(e)
  }

  norm_vars <- est[vapply(est, \(v) blocks[[v]]$update == "normal", logical(1))]
  var_name <- function(v) paste0("var_", v)

  # 宣告 k 的線性預測子變異數表達式（由出現在 fam$eta 裡的常態區塊 var_<v> 組成）
  eta_var_expr <- function(k, fam_eta, at_q = FALSE, at_node_fn = NULL) {
    e_eta <- if (at_q && !is.null(at_node_fn)) at_node_fn(k, fam_eta)$expr else code_strip(cm, k, fam_eta)
    vs <- intersect(norm_vars, all.vars(e_eta))
    if (length(vs) == 0L) return("0")
    terms <- character()
    for (v in vs) {
      af <- code_affine(e_eta, v)
      if (is.null(af)) next
      c1_s <- note(code_simplify(af$c1), TRUE)
      idx_s <- if (is.null(af$index) || length(af$index) == 0L) "" else paste0("[", paste(vapply(af$index, note, ""), collapse = ", "), "]")
      vref <- paste0(var_name(v), idx_s)
      terms <- c(terms, if (identical(c1_s, "1") || identical(c1_s, "-1")) vref else sprintf("(%s)^2 * %s", c1_s, vref))
    }
    # 雙線性交互項（例如 a[item] * theta[person]）
    if (length(vs) >= 2L) {
      for (i in seq_len(length(vs) - 1L)) {
        for (j in seq.int(i + 1L, length(vs))) {
          v1 <- vs[i]; v2 <- vs[j]
          a1 <- code_affine(e_eta, v1)
          if (is.null(a1) || !(v2 %in% all.vars(a1$c1))) next
          a12 <- code_affine(a1$c1, v2)
          if (is.null(a12)) next
          g_s <- note(code_simplify(a12$c1), TRUE)
          idx1 <- if (is.null(a1$index) || length(a1$index) == 0L) "" else paste0("[", paste(vapply(a1$index, note, ""), collapse = ", "), "]")
          idx2 <- if (is.null(a12$index) || length(a12$index) == 0L) "" else paste0("[", paste(vapply(a12$index, note, ""), collapse = ", "), "]")
          p_term <- sprintf("%s%s * %s%s", var_name(v1), idx1, var_name(v2), idx2)
          terms <- c(terms, if (identical(g_s, "1") || identical(g_s, "-1")) p_term else sprintf("(%s)^2 * %s", g_s, p_term))
        }
      }
    }
    if (length(terms) == 0L) "0" else paste(terms, collapse = " + ")
  }

  target_text <- function(k) {
    d <- cm$ir$decls[[k]]
    used_data <<- union(used_data, intersect(d$target, data_names))
    d$target
  }
  resp_text <- function(k) if (isTRUE(cm$families[[k]]$log_response)) sprintf("log(%s)", target_text(k)) else target_text(k)

  at_node <- NULL
  person_of <- NULL
  n_person <- 0L
  Q <- 0L
  fn_lines <- character()
  if (collapse) {
    n_person <- length(cm$values[[latent]])
    Q <- nrow(setup$nodes)
    at_node <- function(k, e) {
      who <- NULL
      walk <- function(e) {
        if (is.name(e) && as.character(e) == latent) code_stop("`%s` is read without an index", latent)
        if (!is.call(e)) return(e)
        if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]]) && as.character(e[[2L]]) == latent) {
          who <<- c(who, list(e[[3L]]))
          return(quote(nodes[q]))
        }
        for (i in seq_along(e)[-1L]) if (!identical(e[[i]], quote(expr = ))) e[[i]] <- walk(e[[i]])
        e
      }
      out <- walk(code_strip(cm, k, e))
      list(expr = out, who = if (length(who) > 0L) who[[1L]])
    }
    person_of <- function(k) {
      d <- cm$ir$decls[[k]]
      who <- NULL
      for (e in c(jaba.ir::ir_dist_args(d), list(cm$families[[k]]$eta))) {
        if (is.null(e)) next
        r <- at_node(k, e)
        if (!is.null(r$who)) who <- r$who
      }
      who
    }
    fline <- function(ind, ...) fn_lines <<- c(fn_lines, paste0(strrep(" ", ind), sprintf(...)))
    fline(2, "# Variational E step (CVB): expected variational lower bound at every node of %s", latent)
    fline(2, "e_step <- function() {")
    fline(4, "joint <- matrix(log_w, %d, %d, byrow = TRUE)", n_person, Q)
    fline(4, "for (q in seq_len(%d)) {", Q)
    for (ch in setup$latent_children) {
      k <- ch$decl
      fam <- cm$families[[k]]
      y <- target_text(k)
      who <- note(person_of(k))
      eta_s <- note(at_node(k, fam$eta)$expr)
      v_s <- eta_var_expr(k, fam$eta, at_q = TRUE, at_node_fn = at_node)
      if (fam$type == "logit") {
        sz_s <- note(code_strip(cm, k, fam$size), TRUE)
        fline(6, "eta <- %s", eta_s)
        fline(6, "xi <- sqrt(pmax(eta^2 + (%s), 0))", v_s)
        fline(6, "joint[, q] <- joint[, q] + sum_by((%s - 0.5 * %s) * eta + %s * (-0.5 * xi - log1p(exp(-xi))), %s, %d)",
          y, sz_s, sz_s, who, n_person)
      } else if (fam$type == "probit") {
        fline(6, "eta <- %s", eta_s)
        fline(6, "joint[, q] <- joint[, q] + sum_by(pnorm(ifelse(%s > 0.5, eta, -eta), log.p = TRUE) - 0.5 * (%s), %s, %d)",
          y, v_s, who, n_person)
      } else if (fam$type == "gauss") {
        sc_s <- note(at_node(k, fam$scale)$expr, TRUE)
        fline(6, "eta <- %s", eta_s)
        fline(6, "joint[, q] <- joint[, q] + sum_by(rep_len(-0.5 * log(2 * pi * (%s)^2) - 0.5 * ((%s - eta)^2 + (%s)) / (%s)^2, %d), %s, %d)",
          sc_s, resp_text(k), v_s, sc_s, cm$ir$decls[[k]]$n_rows, who, n_person)
      } else {
        code_stop("the %s rows of `%s` in the CVB E step", fam$type, y)
      }
    }
    fline(4, "}")
    fline(4, "top <- apply(joint, 1, max)")
    fline(4, "lse <- top + log(rowSums(exp(joint - top)))")
    fline(4, "list(weights = exp(joint - lse), elbo_units = sum(lse))")
    fline(2, "}")
  }

  body <- character()
  line <- function(ind, ...) body <<- c(body, paste0(strrep(" ", ind + 4L), sprintf(...)))
  on_latent <- function(k) k %in% setup$weighted_decls

  for (v in est) {
    b <- blocks[[v]]
    n <- b$n_elem
    a <- lapply(jaba.ir::ir_dist_args(cm$ir$decls[[b$prior_decl]]), \(e) code_strip(cm, b$prior_decl, e))
    if (b$update == "normal") {
      line(0, "# CAVI update for normal block %s: q(%s) = N(%s, var_%s)", v, v, v, v)
      line(0, "prec <- rep_len(1 / (%s)^2, %d)", note(a$sd, TRUE), n)
      line(0, "num <- rep_len((%s) / (%s)^2, %d)", note(a$mean, TRUE), note(a$sd, TRUE), n)
      for (child in b$children) {
        if (code_dropped(g, v, child$decl)) next
        m <- msg_of(b, child)
        kc <- m$decl
        fam <- cm$families[[kc]]
        use_q <- on_latent(kc)
        eta_expr <- if (use_q) at_node(kc, fam$eta)$expr else code_strip(cm, kc, fam$eta)
        if (use_q) {
          for (f in intersect(c("c0", "c1", "scale", "size"), names(m))) m[[f]] <- at_node(kc, m[[f]])$expr
        }
        v_s <- eta_var_expr(kc, fam$eta, at_q = use_q, at_node_fn = at_node)
        c1_s <- note(m$c1, TRUE)
        c0_s <- note(m$c0, TRUE)
        grp_s <- note(m$group)
        y_s <- target_text(kc)
        # 若 c1 含其他常態區塊（如 2PL 的 a * theta），補上 E[c1^2] 的變異數項
        other_in_c1 <- intersect(setdiff(norm_vars, v), all.vars(m$c1))
        c1_var_s <- "0"
        if (length(other_in_c1) > 0L) {
          c1_terms <- character()
          for (ov in other_in_c1) {
            af_o <- code_affine(m$c1, ov)
            if (is.null(af_o)) next
            g_s <- note(code_simplify(af_o$c1), TRUE)
            idx_o <- if (is.null(af_o$index) || length(af_o$index) == 0L) "" else paste0("[", paste(vapply(af_o$index, note, ""), collapse = ", "), "]")
            c1_terms <- c(c1_terms, if (identical(g_s, "1") || identical(g_s, "-1")) paste0(var_name(ov), idx_o) else sprintf("(%s)^2 * %s%s", g_s, var_name(ov), idx_o))
          }
          if (length(c1_terms) > 0L) c1_var_s <- paste(c1_terms, collapse = " + ")
        }
        e_c1_sq_s <- if (c1_var_s == "0") sprintf("(%s)^2", c1_s) else sprintf("((%s)^2 + (%s))", c1_s, c1_var_s)
        ind <- 0L
        if (use_q) {
          line(0, "for (q in seq_len(%d)) {", Q)
          line(2, "w <- W[%s, q]", note(person_of(kc)))
          ind <- 2L
        }
        wt_pre <- if (use_q) "w * " else ""
        if (fam$type == "logit") {
          sz_s <- note(m$size, TRUE)
          line(ind, "eta <- %s", note(eta_expr))
          line(ind, "om <- pg_mean(%s, sqrt(pmax(eta^2 + (%s), 0)))", sz_s, v_s)
          line(ind, "prec <- prec + sum_by(%som * %s, %s, %d)", wt_pre, e_c1_sq_s, grp_s, n)
          line(ind, "num <- num + sum_by(%s((%s - 0.5 * %s) * %s - om * %s * %s), %s, %d)",
            wt_pre, y_s, sz_s, c1_s, c0_s, c1_s, grp_s, n)
        } else if (fam$type == "probit") {
          line(ind, "eta <- %s", note(eta_expr))
          line(ind, "z_bar <- probit_mean(%s, eta)", y_s)
          line(ind, "prec <- prec + sum_by(%s%s, %s, %d)", wt_pre, e_c1_sq_s, grp_s, n)
          line(ind, "num <- num + sum_by(%s(z_bar * %s - %s * %s), %s, %d)", wt_pre, c1_s, c0_s, c1_s, grp_s, n)
        } else if (fam$type == "gauss") {
          sc_s <- note(m$scale, TRUE)
          line(ind, "prec <- prec + sum_by(%s%s / (%s)^2, %s, %d)", wt_pre, e_c1_sq_s, sc_s, grp_s, n)
          line(ind, "num <- num + sum_by(%s(%s * %s - %s * %s) / (%s)^2, %s, %d)",
            wt_pre, resp_text(kc), c1_s, c0_s, c1_s, sc_s, grp_s, n)
        } else {
          code_stop("the %s rows of `%s` under CAVI normal block `%s`", fam$type, child$target, v)
        }
        if (use_q) line(0, "}")
      }
      line(0, "%s[] <- num / prec", v)
      line(0, "%s[] <- 1 / prec", var_name(v))
    } else if (b$update %in% c("gamma", "invgamma")) {
      line(0, "# CAVI update for %s block %s", b$update, v)
      line(0, "shape_%s <- rep_len(%s, %d)", v, note(a$shape), n)
      line(0, "rate_%s <- rep_len(1 / %s, %d)", v, note(if (b$update == "gamma") a$scale else a$rate, TRUE), n)
      for (child in b$children) {
        if (code_dropped(g, v, child$decl)) next
        m <- msg_of(b, child)
        kc <- m$decl
        fam <- cm$families[[kc]]
        use_q <- on_latent(kc)
        if (use_q) for (f in intersect(c("eta", "scale1"), names(m))) m[[f]] <- at_node(kc, m[[f]])$expr
        v_s <- eta_var_expr(kc, fam$eta, at_q = use_q, at_node_fn = at_node)
        tgt_var <- if (child$target %in% norm_vars) sprintf(" + %s", var_name(child$target)) else ""
        ind <- 0L
        if (use_q) {
          line(0, "for (q in seq_len(%d)) {", Q)
          line(2, "w <- W[%s, q]", note(person_of(kc)))
          ind <- 2L
        }
        wt_pre <- if (use_q) "w * " else ""
        line(ind, "shape_%s <- shape_%s + sum_by(rep_len(%s0.5, %d), %s, %d)", v, v, wt_pre, cm$ir$decls[[kc]]$n_rows, note(m$group), n)
        line(ind, "rate_%s <- rate_%s + sum_by(%s0.5 * ((%s - (%s))^2 + (%s)%s) / (%s)^2, %s, %d)",
          v, v, wt_pre, resp_text(kc), note(m$eta), v_s, tgt_var, note(m$scale1, TRUE), note(m$group), n)
        if (use_q) line(0, "}")
      }
      if (b$update == "gamma") {
        line(0, "%s[] <- shape_%s / rate_%s", v, v, v)
      } else {
        # Values carry 1 / E[1/s2] = rate / shape during updates so 1 / sd^2 = E[1/s2]
        line(0, "%s[] <- rate_%s / shape_%s", v, v, v)
      }
    }
    body <- c(body, "")
  }

  num17 <- function(x) paste0("c(", paste(format(x, digits = 17), collapse = ", "), ")")
  head <- c(
    sprintf("# %s algorithm written by jaba.code::cond_code() (jaba %s).",
      if (collapse) "CVB (Collapsed Variational Bayes)" else "CAVI (Coordinate Ascent Variational Inference)",
      utils::packageVersion("jaba")),
    sprintf("%s <- function(data, max_iter = 500, tol = 1e-6, init = list()) {", name),
    "  sum_by <- function(x, g, n) {",
    "    s <- rowsum(x, rep_len(g, length(x)))",
    "    replace(numeric(n), as.integer(rownames(s)), s[, 1])",
    "  }",
    "  pg_mean <- function(size, xi) ifelse(abs(xi) < 1e-6, size / 4, size * tanh(xi / 2) / (2 * xi))",
    "  probit_mean <- function(y, eta) {",
    "    s <- ifelse(y > 0.5, 1, -1)",
    "    z <- s * eta",
    "    lp <- pnorm(z, log.p = TRUE)",
    "    eta + s * exp(dnorm(z, log = TRUE) - lp)",
    "  }",
    if (collapse) c(
      sprintf("  nodes <- %s", num17(setup$nodes[, 1L])),
      sprintf("  log_w <- %s", num17(setup$log_prior_nodes))
    )
  )
  starts <- character()
  for (v in est) {
    starts <- c(starts, code_start(v, cm$values[[v]], cm$fixed[[v]]))
    if (blocks[[v]]$update == "normal") {
      starts <- c(starts, sprintf("  %s <- rep(0.25, %d)", var_name(v), blocks[[v]]$n_elem))
    } else {
      starts <- c(starts, sprintf("  shape_%s <- rep(2, %d)", v, blocks[[v]]$n_elem),
        sprintf("  rate_%s <- rep(2, %d)", v, blocks[[v]]$n_elem))
    }
  }
  mean_entries <- vapply(est, \(v) {
    if (blocks[[v]]$update == "invgamma") sprintf("%s = ifelse(shape_%s > 1, rate_%s / (shape_%s - 1), rate_%s / shape_%s)", v, v, v, v, v, v)
    else sprintf("%s = %s", v, v)
  }, "")
  sd_entries <- vapply(est, \(v) {
    if (blocks[[v]]$update == "normal") sprintf("%s = sqrt(%s)", v, var_name(v))
    else if (blocks[[v]]$update == "gamma") sprintf("%s = sqrt(shape_%s) / rate_%s", v, v, v)
    else sprintf("%s = ifelse(shape_%s > 2, rate_%s / ((shape_%s - 1) * sqrt(shape_%s - 2)), NA_real_)", v, v, v, v, v)
  }, "")

  c(
    head, "",
    "  # data",
    vapply(sort(used_data), \(x) sprintf("  %s <- data$%s", x, x), ""),
    "", "  # variational initial state",
    starts,
    if (length(fn_lines) > 0L) c("", fn_lines),
    "",
    if (collapse) "  state <- e_step()",
    "  converged <- FALSE",
    "  for (it in seq_len(max_iter)) {",
    sprintf("    before <- c(%s)", paste(est, collapse = ", ")),
    if (collapse) "    W <- state$weights",
    body,
    if (collapse) "    state <- e_step()",
    sprintf("    if (max(abs(c(%s) - before)) < tol) {", paste(est, collapse = ", ")),
    "      converged <- TRUE",
    "      break",
    "    }",
    "  }",
    sprintf("  means <- list(%s)", paste(mean_entries, collapse = ", ")),
    sprintf("  sds <- list(%s)", paste(sd_entries, collapse = ", ")),
    if (collapse) {
      "  list(means = means, sds = sds, values = means, iterations = it, converged = converged, weights = state$weights, eap = as.vector(state$weights %*% nodes))"
    } else {
      "  list(means = means, sds = sds, values = means, iterations = it, converged = converged)"
    },
    "}"
  )
}
