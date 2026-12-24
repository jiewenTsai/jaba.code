\name{jaba.code-internal}
\alias{jaba.code-internal}
\alias{code_graph_engine}
\alias{code_graph_fit}
\alias{code_rules_kind}
\alias{cond_mermaid}
\alias{cond_dot}
\title{Functions Called by the jaba Package}
\description{
\code{code_graph_engine()}, \code{code_graph_fit()} and \code{code_rules_kind()} are called by \code{cond_gibbs()} and \code{cond_ecm()} of the \pkg{jaba} package when they are given a message graph or rules. They are exported for that purpose and are not part of the user interface.

\code{cond_mermaid()} and \code{cond_dot()} are the generics of the \pkg{jaba} package, exported again here together with the methods for message graphs and rules; see \code{\link{cond_mermaid.jaba_cond_messages}}.
}
\keyword{internal}
