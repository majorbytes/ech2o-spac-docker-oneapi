/*
 * SolveEnergyBalance.cpp
 *
 *  Created on: Jul 9, 2010
 *      Author: Marco.Maneta, Aaron.Smith
 */
#define LINEAR_GC 0
#define ARMA_NO_DEBUG //disables armadillo bound checks for speed optimization
#include <armadillo>
#include "Forest.h"

using namespace arma;

UINT4 Forest::SolveCanopyEnergyBalance(
		Basin &bas,
		Atmosphere &atm,
		Control &ctrl,
		REAL8 theta,
		REAL8 thetar,
		REAL8 poros,
		REAL8 rootdepth,
		REAL8 Keff,
		REAL8 psiae,
		REAL8 bclambda,
		REAL8 ra,
		REAL8 &DelCanStor,
		REAL8 &evap_a,
		REAL8 &transp_a,
		UINT4 s, /*Current vegetation species id*/
		UINT4 r, /*Current row*/
		UINT4 c) /*Current column*/
{

  //some constants
  const REAL8 grav = 9.8;
  const REAL8 Vw = 18e-6; // partial molal volume of water m3 mol-1
  const REAL8 Rbar = 8.31446; // Universal gas constant in J K-1 mol-1
  //energy balance parameters
  REAL8 dt = ctrl.dt;
  REAL8 fA, fB, fC; //pooling factors
  REAL8 temp = 0;
  REAL8 rho_a; //density of air
  REAL8 airRH; //air humidity
  REAL8 airTp; // air temperature
  REAL8 es,ea; // saturated vapor pressure
  REAL8 desdTs; // derivative of saturation vapor pressure function with respect to Ts
  REAL8 emissivity; //canopy emissivity
  REAL8 albedo; //canopy albedo
  REAL8 LAI;
  REAL8 BeerK; //Beers-Lambert coefficient
  REAL8 LE, LEmax, H;
  REAL8 z; //terrain height
  REAL8 gamma; //psychrometric constant

  REAL8 sperry_c; //Weibull parameter (exponent)
  REAL8 sperry_d; //Weibull parameter (denominator)
  REAL8 sperry_ks;//maximum vegetation conductance
  //REAL8 root_a;

  REAL8 lambda = lat_heat_vap;
  REAL8 ra_t; //resistance to transpiration ra_t = ra + 1/gc
  REAL8 LET; //latent heat of transpiration
  REAL8 CanStor = 0;
  REAL8 MaxCanStor = 0;

  REAL8 leafRH; //soil relative humidty use in teh calculation of soil vapor pressure for latent heat exchanges
  REAL8 leavesurfRH; //relative humidity of the leave surface. 1 when leave is saturated with intercepted water, airRH when no water
  REAL8 dleafRHdT = 0;
  REAL8 dleafRHdpsi_l = 0;
  //REAL8 dgcdlwp = 0;
  REAL8 dEdlwp = 0;
  REAL8 dEdT = 0;
  REAL8 dLETdlwp = 0;
  REAL8 dLETdT = 0;

  // variables for Sperry's model
  REAL8 Sold = 0;  // Soil Saturation at beginning of t
  REAL8 gp = 0; //plant conductance
  REAL8 gsr = 0; //soil conductance
  REAL8 gsrp = 0; //grs + gp
  REAL8 E = 0; // Temporary calculatio of transpiration
  REAL8 RAI = 0; // Potential Root Area Index, which is maximum active RAI under current root density
	//auxiliary functions to group common terms in derivatives
  REAL8 denfac = 0;

  REAL8 dgsr = 0;
  REAL8 dgp = 0;

  REAL8 gc = 0;
  REAL8 f_gp_den, f_gp_exp; //denominator and exponent of lwp stomatal model
  REAL8 dgcdfgspsi = 0;
  REAL8 dgs_psidpsi = 0;
  
  UINT4 nsp = getNumSpecies();

  if (s == nsp - 1) //for bare soil, water reaching the ground is pp times its proportion of the cell
    evap_a = transp_a = 0;
  else {

    airTp = atm.getTemperature()->matrix[r][c];
    rho_a = AirDensity(airTp); //kgm-3
    z = bas.getDEM()->matrix[r][c];
    gamma = PsychrometricConst(101325, z);
    airRH = atm.getRelativeHumidty()->matrix[r][c];

    ea = SatVaporPressure(airTp) * airRH;

    albedo = _species[s].albedo;
    emissivity = _species[s].emissivity;
    BeerK = _species[s].KBeers;
    LAI = _species[s]._LAI->matrix[r][c];
    RAI = _species[s]._RootMass->matrix[r][c] * _species[s].SRA;
    //root_a = _species[s].RAI_a;

    sperry_c = _species[s].sperry_c;
    sperry_d = _species[s].sperry_d;
    sperry_ks = _species[s].sperry_Kp;

    f_gp_den = _species[s].gs_lwp_den;
    f_gp_exp = _species[s].gs_lwp_exp;
    
    CanStor = getIntercWater(s, r, c);
    MaxCanStor = getMaxCanopyStorage(s, r, c);

    leafRH = 1;
    //min<REAL8>(1.0,Calculate_gs_theta(theta, fc, _species[s].WiltingPoint, 2.0));
    //calculates soil pore relative humidity
    leavesurfRH = airRH + ((1 - airRH) / MaxCanStor) * CanStor;

    //LE = LatHeatCanopy(bas, atm, leavesurfRH, ra, airTp, r, c);

    fA = -4 * emissivity * stefboltz; //pools together net radiation factors
    fB = (-1 / (ra * gamma)) * rho_a * spec_heat_air; // pools together the latent heat factors
    fC = (-1 / (ra)) * rho_a * spec_heat_air; // pools together the sensible heat factors

    evap_a = CanStor < MaxCanStor ? -CanStor / ctrl.dt *
		       powl((CanStor / MaxCanStor), 0.6) :-CanStor / ctrl.dt;

    Sold = (theta - thetar) / (poros - thetar);

    int k = 0;

    /***
     * state variables:
     * x[0]: S - (degree of saturation at time t+1)
     * x[1]: psi_s - soil water potential
     * x[2]: psi_l  leaf water potential
     * x[3]: Ts - Leaf temperature
     ***/

    colvec x(4);
    colvec x_old(4);
    colvec deltax(4);
    colvec F(4);
    mat J = zeros<mat>(4, 4);

    //provide initial guess  for Newton loop
    x[0] = Sold;
    x[1] = psiae * 0.0098 / powl(std::max(x[0], 0.001), bclambda);
    x[2] = x[1];
    x[3] = airTp;

    //used to calculate the gc factors other than f_lwp
    // this information is contained in dgcdfgspsi and is used to calculate gc in the solution scheme below
    CalculateCanopyConduct(bas, atm, ctrl, x[2], dgcdfgspsi, s, r, c);

    do {

      if(ctrl.sw_plant_hydr == 0)
    	  x[2] = x[1];

      lambda = x[3] < 0 ? lat_heat_vap + lat_heat_fus : lat_heat_vap;

	  gc = dgcdfgspsi * Calculate_gs_lwp(x[2], f_gp_exp, f_gp_den);
	  dgs_psidpsi = - dgcdfgspsi * f_gp_exp * powl(x[2]/f_gp_den, f_gp_exp) /
	                    ( x[2] * ( powl(x[2]/f_gp_den, f_gp_exp) + 1) *
 	                       ( powl(x[2]/f_gp_den, f_gp_exp) + 1) );

	if (gc < 1e-13)
	  gc = 1e-13;

	ra_t = ra + (1 / gc);

	x[0] = x[0] < RNDOFFERR ? RNDOFFERR : x[0]; //check saturation

	temp = -x[2] * 1e6  * Vw / (Rbar * (x[3]+273.15)); //1e6 to convert from MPa to Pa or J/m3
	//leafRH = (temp > -708.4) ? std::min<REAL8>(1,expl(temp)) : 0;
	leafRH = std::min<REAL8>(1,expl(temp));

	if(abs(evap_a)<RNDOFFERR){
	  LE = 0.0;
	} else {
	  LEmax = evap_a * (rho_w * lambda); // max latent heat from water available (negative value)
	  LE = std::max<REAL8>(LatHeatCanopy(bas,atm,leavesurfRH,ra,x[3],r,c),LEmax);
	}
	LET = LatHeatCanopy(bas, atm, leafRH, ra_t, x[3], r, c);
	H = SensHeatCanopy(atm, ra, x[3], r, c);
	E = std::max<REAL8>(0.0,-LET / (rho_w * lambda));

	F[0] = (x[0] - Sold) * (poros - thetar) * rootdepth / dt + E;
	F[1] = psiae * 0.0098 / powl(x[0], bclambda) - x[1];
	F[2] = 0;
	F[3] = NetRadCanopy(atm, x[3], emissivity, albedo, BeerK, LAI, r, c)
	  + LE + H + LET;
	
	// --------------------------------------------------------------
	// Plant Hydraulics - Sperry Stuff (only if Plant_Hyd is on)
	//    the conversion coefficients are: 
	//          1e6 in the numerator to convert Keff from m/s to micrometers/s
	//          1e6 in the *numerator* again to convert Pa (rootdepth*grav*rho_w) to MPa in the denominator
	// --------------------------------------------------------------	
	if(ctrl.sw_plant_hydr){
	  gsr = Keff * 1e6 * powl(x[0], 2 * bclambda + 3) * sqrt(RAI)
	                / ( PI * rootdepth * grav * rho_w) * 1e6;

	  gp = (x[3] < 0) ? sperry_ks :
	    sperry_ks * expl(-powl(x[2] / sperry_d, sperry_c));//prevent irrational

	  denfac = gsr + gp * LAI;

	  gsrp = denfac < 1e-12 ? 0 : LAI * gsr * gp / denfac;//prevents division by 0

	  if (gc < 1e-12){
      F[2] = 0;
    }
    else{
      F[2] = gsrp * std::max<REAL8>(0.0,x[2] - x[1]) - E * 1e6;
    } 
    //F[2] = gc < 1e-12 ? 0 : gsrp * std::max<REAL8>(0.0,x[2] - x[1]) - E * 1e6;
	  //if no demand, shutdown supply
	}//end of sperry stuff

	//*************************************************
	// Stuff for Jacobian calculation of F
	//*************************************************

	dleafRHdT = leafRH * x[2] * rho_w * grav * Vw / (Rbar*powl((x[3]+273.15),2));

	dleafRHdpsi_l = (leafRH==1) ? 0 : -rho_w*grav*Vw*leafRH/(Rbar*(x[3]+273.15));

	es = SatVaporPressure(x[3]);
	desdTs = es * ((17.3 / (x[3] + 237.3)) - 17.3*x[3] / (powl(x[3] + 237.3, 2)));

	//dgcdlwp =-dgcdfgspsi * lwp_c * powl(x[2] / lwp_den, lwp_c)/ (x[2] * (powl(x[2]/lwp_den, lwp_c) + 1) * ( powl(x[2]/lwp_den, lwp_c) + 1));

	if ((dgcdfgspsi == 0) || (dgs_psidpsi == 0)){
	  dLETdlwp = 0;
	  if (gc < 1e-12)
	      LET = E = 0;
	} else {
	  dLETdlwp = spec_heat_air * rho_a * (ea * (dgs_psidpsi/powl(gc,2) ) -
					      es * (dleafRHdpsi_l * ra_t + leafRH * dgs_psidpsi/powl(gc,2)) ) /
	                                     (gamma * powl(ra_t,2));
	}
	
	dLETdT = -rho_a * spec_heat_air / (ra_t * gamma) * (desdTs * leafRH + es * dleafRHdT);

	dEdlwp = -dLETdlwp / (rho_w * lambda);
	dEdT = -dLETdT / (rho_w * lambda);

	//------------------------------------------------
	// Fill out the jacobian
	//------------------------------------------------	
	J(0, 0) = rootdepth * (poros - thetar) / dt;
	J(0, 1) = (ctrl.sw_plant_hydr==0) ? dEdlwp : 0; //toggle between hydr on and off
	J(0, 2) = (ctrl.sw_plant_hydr==1) ? dEdlwp : 0; //toggle between hydr on and off
	J(0, 3) = (E==0) ? 0.0 : dEdT;

	J(1, 0) = -bclambda * psiae * powl(x[0], -(bclambda + 1));
	J(1, 1) = -1;

	// no flow if gc small, below linear model, hydr is off
	if (gc < 1e-12 || !ctrl.sw_plant_hydr) {
	  J(2, 0) = J(2, 1) = J(2, 3) = 0;
	  J(2, 2) = 1;
	} else {
	  dgsr = Keff * 1e6 * powl(x[0], 2 * bclambda + 2) * sqrt(RAI)* (2 * bclambda + 3) /
	    ( PI * rootdepth * grav * rho_w)	* 1000000;

	  dgp = -gp * sperry_c * powl(x[2] / sperry_d, sperry_c) / x[2];

	  J(2, 0) = (gp * LAI * (dgsr * denfac - gsr * dgsr) / powl(denfac , 2)) * (x[2] - x[1]); //quotient rule dF[2]/dx[0]
	  // J(2, 0) = (dgsr * gp * LAI / denfac - gsr * dgsr * gp * LAI / (denfac * denfac)) * (x[2] - x[1]);
	  J(2, 1) = -gsrp;
	  J(2, 2) = ((gsr * LAI * dgp * denfac - gsr * powl(LAI,2) * dgp * gp) /
		     powl(denfac,2)) * (x[2] - x[1]) + gsrp - dEdlwp * 1e6;  //quotient rule dF[2]/dx[2]
	  // J(2, 2) = (gsr*dgp*LAI/denfac - gsr * gp * dgp * LAI * LAI / (denfac * denfac))* (x[2] - x[1]) + gsrp - dEdlwp * 1e6;
	  J(2, 3) = (-dEdT);
	}

	J(3, 1) = (ctrl.sw_plant_hydr == 0) ? dLETdlwp : 0;
	J(3, 2) = (ctrl.sw_plant_hydr == 1) ? dLETdlwp : 0;
	J(3, 3) = (fA * powl(x[3] + 273.2, 3) + fB * desdTs * leavesurfRH + fC + dLETdT);

	/*******************************
	 End of calculation of Jacobian
        ********************************/

	if (!solve(deltax, J, -F, solve_opts::equilibrate)) {
	  cout << "Singular Jacobian found in Newton solver for canopy balance.\n";	  
         break;
	}

	// damped Newton method to reduce linear step when derivative sends LWP x[2]<0
	REAL8 dmp = 1;
	x_old = x;
	do{
	x = x_old + deltax * dmp;
	dmp*=0.75;

	}while(x[2] < 0);

	k++;

       x.replace(datum::inf, 0);

	x[2] = x[2] < x[1] ? x[1] : x[2]; //no negative flow (leaf to root)
	
    } while (norm(F, "inf") > 0.000001 && k < MAX_ITER);

    if (k >= MAX_ITER)
      std::cout	<< "WARNING: non-convergence in canopy energy balance at cell row: "
		<< r << " col: " << c << " closure err: " << norm(deltax, 2)
		<< endl;

    if (x[3] < atm.getTemperature()->matrix[r][c]) { //if the calc canopy temp is lower than air temp make it air temp
      LET = LatHeatCanopy(bas, atm, leafRH, ra_t, x[3], r, c);
      H = SensHeatCanopy(atm, ra, x[3], r, c);
      LE = std::max<REAL8>(LatHeatCanopy(bas,atm,leavesurfRH,ra,x[3],r,c),LEmax);
      x[3] = atm.getTemperature()->matrix[r][c];
      _species[s]._Temp_c->matrix[r][c] = x[3];
    } else {
      H = SensHeatCanopy(atm, ra, x[3], r, c);
    }

    _species[s]._Temp_c->matrix[r][c] = x[3];
    CalculateCanopyConduct(bas, atm, ctrl, x[2], dgcdfgspsi, s, r, c); //Updates canopy conduct with final values of soil potential
    evap_a = std::min<REAL8>(-evap_a, fabs(-LE / (rho_w * lambda))); //swap sign since outgoing evaporation is negative
    transp_a = std::max<REAL8>(0.0, -LET / (rho_w * lambda)); //swap sign since outgoing evaporation is negative

    DelCanStor -= evap_a * ctrl.dt;

    _species[s]._NetR_Can->matrix[r][c] = NetRadCanopy(atm, x[3],emissivity, albedo, BeerK, LAI, r, c);
    _species[s]._LatHeat_Can->matrix[r][c] = LE + LET; //LatHeatCanopy(atm, ra, Ts1, r, c);
    _species[s]._SensHeat_Can->matrix[r][c] = SensHeatCanopy(atm, ra, x[3], r, c);
    _species[s]._LeafWatPot->matrix[r][c] = x[2] < 15 ? -x[2] : -15; //cap lwf at -15 MPa

    ///////////this chunk of code is to make sure we are not transpiring below residual moisture content
    /////////// Probably not needed anymore since mass balance is enforced in the system of eqs.
    /////////// solved in this function
    REAL8 Tp = transp_a * ctrl.dt;

    if ((theta - thetar) * rootdepth < Tp) { ///TODO: change to wilting point (not residual water content)
      Tp = (theta - thetar) * rootdepth;
      transp_a = Tp / ctrl.dt;
    }

    //////////////////////////////////////////

    _species[s]._ET->matrix[r][c] = evap_a + transp_a;
    _species[s]._Transpiration->matrix[r][c] = transp_a;

    _species[s]._WaterStorage->matrix[r][c] -= evap_a * ctrl.dt;

  }

  return EXIT_SUCCESS;
}
