RUNS Directory
	Contains LLR solutions. The different types of files are described below.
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

SCRIPTS Directory:
-EarthUs.f: 
	Compute direction cosines Ui and Ui Uj (a/r)3 due to Moon and Sun from
		Chapront-Touze and Chapront (1988) ELP 2000-85: a semi-analytical lunar ephemeris adequate for historical times.
		Chapront-Touze and Chapront (1991  Lunar tables and programs from 4000 B.C. to A.D. 8000.
	    Souchay et al. (1999) Corrections and new developments in rigid earth nutation theory. III. Final tables “REN-2000” including crossed-nutation and spin-orbit coupling effects.

NOTEBOOKS Directory:
-Plot_LLR_RMSE.ipynb: 
	Compute annual Weighted Root-Mean-Squared Error of a LLR solution
-Plot_2dcontours.ipynb:
	Plot 1 and 2 sigma gaussian contours for tide related parameters based on LLR solution correlation matrix
-Empirical_libration_coefficients.ipynb:
	For a given LLR solution, plot the sum of the empirical libration coefficients of the Moon.
-Compare_LLR_solution:
	Compare the parameters formal errors of two LLR solutions
-Orbital_rates.ipynb:
	Using Uij matrix elements and time delays from LLR solution, compute the first and second degree time derivative 
	of lunar semi-major axis, eccentricity and inclination, and Earth's rotationnal velocity and obliquity.
	Earth tides, Moon tides and Moon CMB dissipation are taken into account.
