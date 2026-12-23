\name{appHelper}
\alias{createRV}
\alias{printTex}
\alias{ymca}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
  Helper Functions for Model Appendix
}
\description{
  Miscellaneous helper functions used by code to create
  tables and figures for Appendix G (model results).
}
\usage{
createRV(df)
printTex(tex, outnam = "texTab", landscape = FALSE)
ymca()
}
\arguments{
  \item{df}{\code{mixed} -- data frame with rownames that contain run labels like \code{'R24.01.v2a'};
    returns vector of simplified run labels like \code{'R24v2'}}
  \item{tex}{\code{character} -- chunk of tex code describing a table}
  \item{outnam}{\code{character} -- output file name}
  \item{landscape}{\code{logical} -- if \code{TRUE}, print to a landscape PDF}
}
\details{
  Miscellaneous helper functions used by Appendix G code:
  \itemize{
    \item \code{createRV} -- create a run label comprising Run and Version (Gemini 261112)
    \item \code{printTex} -- print a LaTeX insert to a file for use by \code{PBStools::texWrap}
    \item \code{ymca} -- add a y-axis with large numbers delimited by \code{'big.mark'}
  }
}
\value{
	Various wonders to behold.
}
\author{
  \href{mailto:rowan.haigh@dfo-mpo.gc.ca}{Rowan Haigh}, Program Head -- Offshore Rockfish\cr
  Pacific Biological Station (PBS), Fisheries & Oceans Canada (DFO), Nanaimo BC\cr
  \emph{locus opus}: remote office, Vancouver BC\cr
  Last modified \code{Rd: 2026-12-23}
}
%% ~Make other sections like Warning with \section{Warning }{....} ~
\seealso{
In package \pkg{PBStools}\cr
  \code{\link[PBStools]{texWrap}}
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory (show via RShowDoc("KEYWORDS")):
\keyword{misc}
% \keyword{ ~kwd2 }
% Use only one keyword per line.
% For non-standard keywords, use \concept instead of \keyword:
\concept{appFuns}
% \concept{ ~cpt2 }
% Use only one concept per line.
