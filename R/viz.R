# 訊息圖與規則的圖：變數節點、因子節點、每條訊息一條邊。輸出交給 jaba.ir 的三個函數。

viz_colour <- function(kind) jc_internal("viz_node_colour")(kind)

# g：cond_messages() 的圖。r：cond_rules() 的規則（給了就照規則標每個節點做什麼、第幾個做）
messages_graph_data <- function(g, r = NULL) {
  plan <- g$plan
  closed <- jc_internal("viz_closed_updates")
  act <- if (is.null(r)) NULL else stats::setNames(r$nodes$act, r$nodes$node)
  place <- if (is.null(r)) NULL else stats::setNames(seq_len(nrow(r$nodes)), r$nodes$node)
  node_row <- function(id, label, role, shape, kind) {
    col <- viz_colour(kind)
    data.frame(id = id, label = label, role = role, shape = shape, fill = col[["fill"]], border = col[["border"]])
  }
  # 變數節點：沒有規則時標計畫的更新方式，有規則時標規則
  var_rows <- lapply(plan, \(b) {
    v <- b$var
    own <- v %in% c(names(g$custom$gibbs), names(g$custom$ecm))
    if (is.null(act)) {
      what <- if (own) sprintf("%s, own step", b$update) else b$update
      kind <- if (own) "own" else if (b$update %in% closed) "closed" else "open"
      return(node_row(v, sprintf("%s [%d]\n%s", v, as.integer(b$n_elem), what), what, "ellipse", kind))
    }
    a <- act[[v]]
    kind <- if (own) "own" else switch(a, `sum out` = "summed", metropolis = "open", cavi = "closed", "closed")
    node_row(v, sprintf("%d. %s [%d]\n%s", place[[v]], v, as.integer(b$n_elem), a), a, "ellipse", kind)
  })
  added_rows <- lapply(g$added, \(a) {
    lab <- if (is.null(act)) sprintf("%s [%d]\nown step", a$name, length(a$start)) else
      sprintf("%d. %s [%d]\nown step", place[[a$name]], a$name, length(a$start))
    node_row(a$name, lab, "own step", "ellipse", "own")
  })
  # 因子節點：每個宣告一個。一個宣告可以同時是某個節點的先驗和別的節點讀到的列（階層），所以先驗不另外畫。
  # add_message() 加的各一個
  fac_id <- function(m) if (isTRUE(m$added)) sprintf("added_%s", m$from) else sprintf("decl_%d", m$decl)
  fac_label <- function(m) {
    if (isTRUE(m$added)) return(sprintf("%s\n(added)", m$from))
    d <- g$cm$ir$decls[[m$decl]]
    sprintf("%s ~\n%s", d$target, sub("^d", "", d$dist))
  }
  ids <- vapply(g$messages, fac_id, "")
  first <- !duplicated(ids)
  fac_rows <- lapply(g$messages[first], \(m) {
    prior <- !isTRUE(m$added) && g$cm$ir$decls[[m$decl]]$target %in% names(plan)
    data.frame(id = fac_id(m), label = fac_label(m), role = if (prior) "prior" else "factor", shape = "box",
      fill = if (prior) "#F7FAFC" else "#E2E8F0", border = if (prior) "#718096" else "#1A202C")
  })
  edges <- do.call(rbind, lapply(seq_along(g$messages), \(i) {
    m <- g$messages[[i]]
    state <- if (isTRUE(m$dropped)) "dropped" else if (isTRUE(m$added)) "added" else if (isTRUE(m$changed)) "changed" else "dag"
    data.frame(from = ids[i], to = m$to, kind = state, label = if (state == "dag") m$kind else sprintf("%s, %s", m$kind, state))
  }))
  nodes <- do.call(rbind, c(fac_rows, var_rows, added_rows))
  # 擴充變數（Pólya–Gamma、probit 的潛在反應）：規則裡有 (augment) 時畫成一個節點，接到用到它的宣告
  if (!is.null(act) && "(augment)" %in% names(act)) {
    col <- viz_colour(if (act[["(augment)"]] == "draw") "closed" else "summed")
    nodes <- rbind(nodes, data.frame(id = "augment", label = sprintf("%d. (augment)\n%s", place[["(augment)"]], act[["(augment)"]]),
      role = sprintf("augment: %s", act[["(augment)"]]), shape = "hexagon", fill = col[["fill"]], border = col[["border"]]))
    aug <- intersect(sprintf("decl_%d", augmented_decls(plan)), nodes$id)
    if (length(aug) > 0) edges <- rbind(edges, data.frame(from = aug, to = "augment", kind = "dag", label = ""))
  }
  rownames(nodes) <- NULL
  rownames(edges) <- NULL
  title <- if (is.null(r)) "jaba messages" else sprintf("jaba rules (%s%s)", r$method,
    if (length(r$changed) > 0) sprintf(", changed: %s", paste(r$changed, collapse = ", ")) else "")
  structure(list(nodes = nodes, edges = edges, view = if (is.null(r)) "messages" else "rules", title = title),
    class = "jaba_graph_data")
}

#' Draw the message graph or the rules
#'
#' The graph of [cond_messages()] and the rules of [cond_rules()] as Mermaid
#' text, Graphviz DOT text or a base R plot.
#'
#' Ellipses are the nodes (blocks of unknowns), labelled with their size and
#' the family of their update. Boxes are the declarations of the model: one
#' box per declaration, even when it is both the prior of one node and a row
#' another node reads. An arrow is a message from a declaration to a node,
#' labelled with its kind. A message changed with [set_message()] or added
#' with [add_message()] is drawn thick, one dropped with [drop_message()]
#' dashed. A node with a step of your own ([change_node()], [add_node()]) is
#' marked.
#'
#' For rules, each node also carries its place in one pass and what is done
#' with it (`draw`, `mode`, `sum out`), and the augmentation variables are a
#' hexagon attached to the declarations that use them.
#'
#' @param x A graph from [cond_messages()] or rules from [cond_rules()].
#' @param ... Passed to [jaba.ir::ir_mermaid()] (`direction =`),
#'   [jaba.ir::ir_dot()] (`rankdir =`) or [jaba.ir::ir_plot()] (`main =`).
#' @return `cond_mermaid()` and `cond_dot()` return one string. `plot()` draws
#'   and returns the node and edge tables invisibly.
#' @examples
#' \dontrun{
#' g <- cond_messages(cm)
#' cat(cond_mermaid(g))
#' plot(set_message(g, "y", "a", c1 = "theta[person]"))
#' plot(cond_rules(g, "ecm"))
#' }
#' @name cond_mermaid.jaba_cond_messages
#' @aliases cond_dot.jaba_cond_messages plot.jaba_cond_messages
#'   cond_mermaid.jaba_cond_rules cond_dot.jaba_cond_rules plot.jaba_cond_rules
NULL

#' @rdname cond_mermaid.jaba_cond_messages
#' @export
cond_mermaid.jaba_cond_messages <- function(x, ...) jaba.ir::ir_mermaid(messages_graph_data(x), ...)

#' @rdname cond_mermaid.jaba_cond_messages
#' @export
cond_dot.jaba_cond_messages <- function(x, ...) jaba.ir::ir_dot(messages_graph_data(x), ...)

#' @rdname cond_mermaid.jaba_cond_messages
#' @export
plot.jaba_cond_messages <- function(x, ...) jaba.ir::ir_plot(messages_graph_data(x), ...)

#' @rdname cond_mermaid.jaba_cond_messages
#' @export
cond_mermaid.jaba_cond_rules <- function(x, ...) jaba.ir::ir_mermaid(messages_graph_data(x$graph, x), ...)

#' @rdname cond_mermaid.jaba_cond_messages
#' @export
cond_dot.jaba_cond_rules <- function(x, ...) jaba.ir::ir_dot(messages_graph_data(x$graph, x), ...)

#' @rdname cond_mermaid.jaba_cond_messages
#' @export
plot.jaba_cond_rules <- function(x, ...) jaba.ir::ir_plot(messages_graph_data(x$graph, x), ...)
