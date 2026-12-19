RUNS Directory
	Contains LLR solutions:
	
	Control: Fitted parameters similar to DE440 solutions, with the following changes:
		- Addition of 43 fitted bias parameters
		- Fixed Observatoire de la Côte d'Azur 3 coordinate rates
	Climate_A: Similar to Control, with the addition of four fitted time delay fractional rates (s1,sr1,s2,sr2)
		The fractional rates constrained by s1=sr1, s2=sr2
	Climate_B: Similar to Control, with the addition of two fitted time delay fractional rates (s2,sr2)
		The fractional rates constrained by s2=sr2

For each solution, the different types of files are described below.
-parerrsol.txt:
	Solution and errors of LLR parameters. If the error is 0, the parameter was fixed.
    4 columns (parameter name, difference between post-fit and pre-fit value, formal 1-sigma error, post-fit solution)
- corrmat.txt: 
	Correlation matrix of the solution. The parameters are ordered following the order of parerrsol.txt
- residuals.txt:
	Residuals of the LLR solution, each line has the following format:
		MJD time tag, 3-character receiving station name, station number, 3-character reflector name, reflector number,
		 linearized post-fit residuals [ns], residual formal sigma, observation hour angle [deg], observation declination [deg],
		 cos(station longitude), sin(station longitude) tan(station longitude)
- linux_ephem: 
	little-endian binary format ephemeride computed from the LLR solution using JPL ephemrides software.
	 Can be opened using scripts available at https://ssd.jpl.nasa.gov/ftp/eph/planets/fortran/
- header.ephem:
	header of the ephemeride.

SCRIPTS directory:
-EarthUs.f: 
	Compute direction cosines Ui and Ui Uj (a/r)3 due to Moon and Sun from
		Chapront-Touze and Chapront (1988) ELP 2000-85: a semi-analytical lunar ephemeris adequate for historical times.
		Chapront-Touze and Chapront (1991  Lunar tables and programs from 4000 B.C. to A.D. 8000.
	    Souchay et al. (1999) Corrections and new developments in rigid earth nutation theory. III. Final tables “REN-2000” including crossed-nutation and spin-orbit coupling effects.

NOTEBOOKS directory:
-Plot_LLR_RMSE.ipynb: 
	Compute annual Weighted Root-Mean-Squared Error of LLR solutions
-Plot_2dcontours.ipynb:
	Plot 1 and 2 sigma gaussian contours for tide related parameters based on LLR solution correlation matrices
-Orbital_rates.ipynb:
	Using Uij matrix elements and time delays from LLR solution, compute the first and second degree time derivative 
	of lunar semi-major axis, eccentricity and inclination, Earth's rotational velocity, Earth's kinetic energy, Lunar orbital energy, and Earth dissipated energy.
	Earth tides, Moon tides and Moon CMB dissipation are taken into account.

DATA directory:
	Contains the LLR data used in each of the solutions, in the Mini Normal Point format, spanning from March 1970 to April 2025.
