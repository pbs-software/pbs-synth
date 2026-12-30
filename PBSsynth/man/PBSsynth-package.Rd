\name{PBSsynth-package}
\alias{PBSsynth-package}
\alias{PBSsynth}
\docType{package}

\title{PBSsynth -- Tools for Manipulating SS3}

\description{
  \pkg{PBSsynth} provides tools for manipulating NOAA's 
  Stock Synthesis 3 (SS3) model platform.
  The added functionality includes:
  \itemize{
  \item reweighting abundance data (by weighting survey and 
    commercial index CVs directly in the `data.ss' file) and 
    composition data (by providing weights in the `control.ss'
    file to adjust sample sizes of proportion-at-ages);
  \item launching MCMC (Monte Carlo Markoff Chain) simulations
    on a Linux server using the \pkg{adnuts} package (Chris Grandin's
    variant of Cole Monnahan's code);
  \item calculating \eqn{B_\text{MSY}}{BMSY} (biomass at maximum 
    sustainable yield) and \eqn{u_\text{MSY}}{uMSY} (exploitation rate
    at MSY), or, more recently, \eqn{B_\text{TRP}}{BTRP} (biomass at
    a target reference point, TRP) and \eqn{u_\text{TRP}}{uTRP} 
    (exploitation rate at TRP); and
  \item customizing Sweave files for individual runs and reweightings
  from various master `Sweave' files.
  }

  The semi-automation offers some time-saving when trying numerous 
  model runs.

  The package depends on other R packages: \pkg{PBSmapping}, 
  \pkg{PBSmodelling}, \pkg{PBSdata}, \pkg{PBStools}, and \pkg{r4ss}. 
  It also imports a sh*tload of functions from \pkg{astsa}, 
  \pkg{compResidual}, \pkg{colorspace}, \pkg{dplyr}, \pkg{grDevices}, 
  \pkg{graphics}, \pkg{here}, \pkg{Hmisc}, \pkg{KernSmooth}, 
  \pkg{Kmisc}, \pkg{lifecycle}, \pkg{MASS}, \pkg{nlme}, \pkg{stats}, 
  \pkg{stringr}, \pkg{tictoc}, \pkg{utils}, and \pkg{xtable}.

  \pkg{PBSsynth} relies heavily on the functionality from the 
  \pkg{r4ss} package by adopting the code from a few functions and 
  creating variants. We acknowledge the original source wherever 
  possible. \emph{Tapez-moi sur les doigts.}
}
\author{
  \href{mailto:rowan.haigh@dfo-mpo.gc.ca}{Rowan Haigh}, Program Head -- Offshore Rockfish\cr
  Pacific Biological Station (PBS), Fisheries & Oceans Canada (DFO), Nanaimo BC\cr
  \emph{locus opus}: remote office, Vancouver BC\cr
  Last modified \code{Rd: 2026-12-30}
}
\section{Farewell}{
  Rowan Haigh (moi) retired from DFO on 30 Dec 2026.
  What started as a quest to preserve my sanity and streamline daily 
  workflows grew into a suite of PBS R packages, first started by Dr. Jon T. Schnute in 2003.
  I am genuinely proud to have built upon Jon's legacy and added an 
  assortment of vivacious tools to facilitate fisheries stock assessments at PBS.
  Please contact me directly at \href{mailto:gyrodinium@gmail.com}{Rowan via gmail}
  or contact the new Program Head for Offshore Rockfish, 
  \href{mailto:nick.fisch@dfo-mpo.gc.ca}{Nick Fisch}.
  Merci au revoir.
}
\keyword{package}
\concept{SS3}


