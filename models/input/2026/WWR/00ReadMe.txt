Widow Rockfish (WWR) 2026 Stock Assessment
===============================================
Model platform : Stock Synthesis 3
Version        : V3.30.24.00-prerel;_safe;_compile_date:_Jul  8 2025;_Stock_Synthesis_by_Richard_Methot_(NOAA)_using_ADMB_13.2

Base run (use Hamel & Cope (2022) lognormal M prior; reduce foreign-period (1965-76) catch by 88% to adjust for midwater trawl predominance in modern years):
---------------------------------------------------------------------
	* B1 R24v2 -- BC coastwide (261028);
		+ 6 fleets (1=TRAWL_FISHERY_BC, 2=WCHG_SYNOPTIC, 3=QCS_SYNOPTIC, 4=WCVI_SYNOPTIC, 5=GIG_HISTORICAL, 6=NMFS_TRIENNIAL)
		+ apply Francis weights: 1.1578, 2.5765, 2.4760, 23.8465 (use 1.0000 for WCVI)
		+ MCMCs run on Linux server (261028): v2a, nsamp=2000, nchain=8, burnin=500/chain, thin=1, extra=FALSE
		+ diagnostics good -- base case

Sensitivity runs (based on R24v2)
---------------------------------MCMC
	* S01 R24v3 (261030) -- increase Hamel prior CV to 100%
		+ use prior LN(-2.407946, 0.83255) for males and females;
		+ applied Francis mean-age weights: w = 1.1522, 2.5752, 2.4759, 23.7730 [set WCVI w=1]
		+ ran MCMCs on Linux server (261030): v3a, nsamp=2,000, nchain=8, burnin=500/chain, thin=1, extra=FALSE
		+ diagnostics good; some fraying in chains; some autocorrelation

	* S02 R25v1 (241103) -- remove CPUE series
		+ remove Tweedie CPUE abundance index series
		+ applied Francis mean-age weights: w = 1.1313, 3.0097, 2.4678, 15.4268 [set WCVI w=1]
		+ ran MCMCs on Linux server (261103): v1a, nsamp=2,000, nchain=8, burnin=500/chain, thin=1, extra=FALSE
		+ diagnostics really good; way too optimistic

	* s03 R26v1 (261103) -- remove GIG & NMFS
		+ remove GIG and NMFS survey data
		+ applied Francis mean-age weights: w = 1.1740, 2.5937, 2.3107, 24.9980 [set WCVI w=1]
		+ run MCMCs on Linux server (261103): v1a, nsamp=2,000, nchain=8, burnin=500/chain, thin=1, extra=FALSE
		+ diagnostics good; some fraying in chains; some autocorrelation

	* S04 R27v1 (261103) -- no ageing error
		+ remove ageing error (set bias=-1, SD=0.001)
		+ applied Francis mean-age weights: w = 1.1331, 2.6194, 2.5471, 19.2538 [set WCVI w=1]
		+ ran MCMCs on Linux server (261103): v1a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics bad; rhat>1.01 for M & R0; chains frayed; persistent autocorrelation

	* S05 R28v1 (261104) -- reduce sigmaR to 0.6
		+ reduce sigmaR from 0.9 (in R24v2) to 0.6
		+ applied Francis mean-age weights: w = 1.0936, 2.5893, 2.4798, 30.2199 [set WCVI w=1]
		+ ran MCMCs on Linux server (261104): v1a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics okay; some autocorrelation; some fraying in chains

	* S06 R29v1 (261104) -- increase sigmaR to 1.2
		+ increase sigmaR from 0.9 (in R24v2) to 1.2
		+ applied Francis mean-age weights: w = 1.1907, 2.6018, 2.4804, 21.2570 [set WCVI w=1]
		+ ran MCMCs on Linux server (261104): v1a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics okay; some autocorrelation in first 3 parameters

	* S07 R30v1 (261104) -- use full RCR for 1965-76
		+ use the full rockfish catch reconstruction (RCR) for 1965-76 (foreign period)
		+ applied Francis mean-age weights: w = 1.1066, 2.6021, 2.5493, 24.0209 [set WCVI w=1]
		+ ran MCMCs on Linux server (261105): v1a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics okay; some autocorrelation; some fraying in chains

	* S08 R31v2 (261217) -- use PJS design-based indices
		+ use design-based abundance indices (from PJS) for WCHG, QCS, and WCVI synoptic surveys
		+ applied Francis mean-age weights: w = 1.1375, 2.5987, 2.6220, 23.3881 [set WCVI w=1]
		+ ran MCMCs on Linux server (261217): v2a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics fair now that WCHG indices are corrrect

	* S09 R32v1 (261104) -- use Dirichlet-multinomial
		+ use Dirichlet-multinomial to fit AF data
		+ ran MCMCs on Linux server (261104): v1a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics okay; some autocorrelation; some fraying in chains

	* S10 R33v1 (261104) -- estimate LnQ
		+ estimate fleet catchability/scalability Ln(Q)
		+ applied Francis mean-age weights: w = 1.1579, 2.5760, 2.4691, 23.9002 [set WCVI w=1]
		+ ran MCMCs on Linux server (261105): v1a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics terrible; all LnQ parameters: rhat > 1.01; lots of autocorrelation

	* S11 R34v1 (261104) -- use PJS DLN CPUE
		+ use PJS delta-lognormal (logit-link) model to derive CPUE abundance series
		+ applied Francis mean-age weights: w = 0.9157, 1.2311, 3.2372, 7.8776 [set WCVI w=1]
		+ ran MCMCs on Linux server (261104): v1a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics good; seems too optimistic

	* S12 R36v1 (261202) -- use sdmTMB DLN CPUE
		+ use sdmTMB delta-lognormal (poisson-link) model to derive CPUE abundance series
		+ applied Francis mean-age weights: w = 0.9595, 0.7991, 2.8961, 3.5544 [set WCVI w=1]
		+ ran MCMCs on Linux server (261202): v1a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics fair; chains frayed and autocorrelation for M and LN(R0)

	* S13 R37v1 (261202) -- use sdmTMB Tweedie p est CPUE
		+ use sdmTMB Tweedie (estimate p=1.67) model to derive CPUE abundance series
		+ applied Francis mean-age weights: w = 1.1038, 1.0134, 2.9945, 4.5320 [set WCVI w=1]
		+ ran MCMCs on Linux server (261202): v1a, nsamp=2,000, nchain=8, burnin=1250/chain, thin=1, extra=FALSE
		+ diagnostics poor; LN(R0) -- one chain went cuckoo and autocorrelation persistent; R-hat failed for male M and LN(R0)

