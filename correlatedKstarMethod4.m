function kstar = correlatedKstarMethod4(k1,k2,k3,g1,g2,g3)
% This function interpolates values between 3 k-distributions to generate
% correlated k (k*) values at g1 location (reference g-space)
%
% Inputs - 
% k1 and g1 - k-distribution and g-space for gas at reference temperature
% and evaluated for Planck temperature equal to reference temperature
% k2 and g2 - k-distribution and g-space for gas at reference temperature
% and evaluated for Planck temperature equal to LOCAL temperature
% k3 and g3 - k-distribution and g-space for gas at LOCAL temperature and
% evaluate for Planck temperature equal to LOCAL temperature
% 
% All k-distributions have local gas concentration
% Procedure followed as described in - 
% Chaojun Wang, Boshu He, Michael F Modest, Tao Ren,
% Efficient full-spectrum correlated-k-distribution look-up table,
% Journal of Quantitative Spectroscopy and Radiative Transfer,
% Volume 219,
% 2018,
% Pages 108-116,
% ISSN 0022-4073,
% https://doi.org/10.1016/j.jqsrt.2018.04.002.
localG = interp1(k2,g2,k1,"linear","extrap");
kstar = interp1(g3,k3,localG,"linear","extrap");
end
