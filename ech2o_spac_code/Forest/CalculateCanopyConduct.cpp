/*
 * CalculateCanopyConduct.cpp
 *
 *  Created on: Jun 23, 2010
 *      Author: Marco.Maneta
 */

#include "Forest.h"

int Forest::CalculateCanopyConduct(const Basin &bas, const Atmosphere &atm,
		const Control &ctrl, const double &lwp, double &dgsdlwp, UINT4 j, UINT4 r, UINT4 c) {

	REAL8 sw_rad;
	REAL8 gsmax;
	REAL8 f_light_coeff, f_vpd_coeff, f_lwp_den, f_lwp_exp;
	REAL8 lai;
	REAL8 airTemp, optTemp, maxTemp, minTemp;
	REAL8 es, ea, vpd;
	REAL8 f_light, f_temp, f_vpd, f_psi;
	REAL8 shelter_factor;
	REAL8 gs, gsmin;


	shelter_factor = 1; //.8; //account to the shading effect of leaves

	sw_rad = atm.getIncomingShortWave()->matrix[r][c];
	gsmax = _species[j].gsmax;
	lai = _species[j]._LAI->matrix[r][c];
	airTemp = atm.getTemperature()->matrix[r][c];
	optTemp = _species[j].TempOpt;
	maxTemp = _species[j].TempMax;
	minTemp = _species[j].TempMin;
	gsmin = _species[j].gsmin * lai + 0.00000000000001; //arbitrary number to add to minimum canopy conductance so its inverse (resistance) doesn't explode if divided by zero conductance

	f_light_coeff = _species[j].gs_light_coeff;

	f_lwp_den = _species[j].gs_lwp_den;
	f_lwp_exp = _species[j].gs_lwp_exp;

	f_vpd_coeff = _species[j].gs_vpd_coeff;
	es = SatVaporPressure(airTemp); //todo urgent: calculate vapor pressure deficit with respect to soil
	ea = es * atm.getRelativeHumidty()->matrix[r][c];
	vpd = es - ea;


	//fc = bas.getFieldCapacity()->matrix[r][c];


	f_light = Calculate_gs_light(sw_rad, f_light_coeff); //TODO: implement light extinction factor when other species in the same cell is taller and has large LAI
	f_temp = Calculate_ft(airTemp, maxTemp, minTemp, optTemp);
	f_vpd = Calculate_gs_vpd(vpd, f_vpd_coeff);
	f_psi = Calculate_gs_lwp(lwp, f_lwp_exp, f_lwp_den);

	gs = gsmax * lai * shelter_factor * f_light * f_temp * f_vpd * f_psi;


	if (gs<gsmin){
		_species[j]._CanopyConductance->matrix[r][c] = gsmin;
		dgsdlwp =  gsmin * shelter_factor; // gsmin scaled by lai somewhere else in this file
	}
	else{
		_species[j]._CanopyConductance->matrix[r][c] = gs;
		dgsdlwp =  gsmax * lai* shelter_factor * f_light * f_temp * f_vpd;
	}

	return EXIT_SUCCESS;
}
