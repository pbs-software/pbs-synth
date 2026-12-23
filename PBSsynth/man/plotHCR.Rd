\name{plotHCR}
\alias{plotHCR}
\title{
  Plot Alternative Harvest Control Rules
}
\description{
  Plot alternative harvest control rule (HCRs) to contrast with DFO's PA HCR.
  The x-axis is spawning biomass in the terminal model year relative to \eqn{B_0}{B0};
  the y-axis is annual exploitation rate.
}
\usage{
plotHCR(S_stat=0.7, option=0:4, hcr.cntl=list(
   S_lrp=0.1, S_usr=0.2, S_trp=0.4, 
   S_high=0.8, S_cap=0.5, S_50=0.25, 
   F_base=0.062, F_max=0.12, F_tiers=c(0.062, 0.09, 0.12)), 
   S_mcmc=NULL, B_mcmc=NULL, 
   png=FALSE, pngres=400, PIN=c(10, 7.5), lang="e")
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{S_stat}{\code{numeric} -- median of relative stock biomass (\eqn{B_{2027}/B_0}{B2027/B0})}
  \item{option}{\code{numeric} -- HCR options, where \itemize{
    \item 0 = default DFO PA (precautionary approach)
    \item 1 = progressive ramped
    \item 2 = multi-step tiered
    \item 3 = asymptotic (concave)
    \item 4 = constant-catch cap
  } }
  \item{hcr.cntl}{\code{numeric} -- list of control points, where \itemize{
    \item \code{S_lrp}  = limit reference point (LRP)
    \item \code{S_usr}  = upper stock reference (USR)
    \item \code{S_trp}  = target reference point (TRP)
    \item \code{S_high} = highest \eqn{B_{2027}/B_0}{B2027/B0} of last ramp or tier
    \item \code{S_cap}  = \eqn{B_{2027}/B_0}{B2027/B0} when catch cap kicks in
    \item \code{S_50}   = \eqn{B_{2027}/B_0}{B2027/B0} that controls shape of the asymptotic curve;
      set \code{S_50=NA} for curve to pass through the point (USR,RRR)
    \item \code{F_base} = equilibrium exploitation rate at TRP (reference removal rate, RRR)
    \item \code{F_max}  = maximum exploitation rate allowed
    \item \code{F_tiers} = exploitation rates for the tiers
  } }
  \item{S_mcmc}{\code{numeric} -- vector of relative terminal biomass from MCMC:
    \eqn{B_{2027} / B_0}{B2027/B0} (or whatever the terminal year might be)}
  \item{B_mcmc}{\code{numeric} -- vector of absolute terminal biomass from MCMC:
    \eqn{B_{2027}}{B2027} (or whatever the terminal year might be)}
  \item{png}{\code{logical} -- if \code{TRUE}, send figure to PNG device}
  \item{pngres}{\code{numeric} -- resolution (pixels/inch) of PNG figure}
  \item{PIN}{\code{numeric} -- dimension (width by height in inches) of the PNG figure}
  \item{lang}{\code{character} -- language ('e'=english, 'f'=french) in the PNG figure}
}
\details{
  Plots the specified HCR options and overlays the posterior distribution
  of S (\eqn{B_{2027}/B_0}{B2027/B0}) from the terminal year (e.g., 2027).
  Idea came from the Dover Sole assessment.
}
\references{
Deroba, J.J. and Bence, J.R. (2008)
\href{https://doi.org/10.1016/j.fishres.2008.01.003}{%
A review of harvest policies: Understanding relative performance of control rules}.
Fisheries Research 94(3). 210-223.

Punt, A.E. (2010) 
Harvest control rules and fisheries management. 
In R. Q. Grafton, R. Hilborn, D. Squires, M. Tait and M. Williams, eds., 
Handbook of Marine Fisheries Conservation and Management, 582-594. 
Oxford University Press.
}
\author{
  \href{mailto:rowan.haigh@dfo-mpo.gc.ca}{Rowan Haigh}, Program Head -- Offshore Rockfish\cr
  Pacific Biological Station (PBS), Fisheries & Oceans Canada (DFO), Nanaimo BC\cr
  \emph{locus opus}: remote office, Vancouver BC\cr
  Last modified \code{Rd: 2026-12-23}
}
\note{
  My good friend Gemini provided the foundational code.
}
%% ~Make other sections like Warning with \section{Warning }{....} ~
%%\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
%%}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory (show via RShowDoc("KEYWORDS")):
\keyword{hplot}
% \keyword{ ~kwd2 }
% Use only one keyword per line.
% For non-standard keywords, use \concept instead of \keyword:
\concept{appFuns}
% \concept{ ~cpt2 }
% Use only one concept per line.
