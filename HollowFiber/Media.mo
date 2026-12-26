within HollowFiber;
package Media "Gas mixtures (ideal or Peng-Robinson) and water/NaCl liquid properties"
  extends Modelica.Icons.MaterialPropertiesPackage;
  import SI = Modelica.Units.SI;
  constant Real R = HollowFiber.Constants.R;

  type EOS = enumeration(
      IdealGas "Ideal-gas law",
      PengRobinson "Peng-Robinson cubic EOS (reduces to the ideal-gas law at low pressure)")
    "Equation of state for gas phases";

  record Species "Pure-gas data. Fits to CoolProp, 275-600 K (cp) and 275-500 K (mu, lambda)"
    extends Modelica.Icons.Record;
    String name;
    SI.Temperature Tc "Critical temperature";
    SI.AbsolutePressure pc "Critical pressure";
    Real omega "Acentric factor";
    Real M(unit="kg/mol") "Molar mass";
    Real cp[4] "Ideal-gas molar cp = cp[1] + cp[2] T + cp[3] T^2 + cp[4] T^3, J/(mol K)";
    SI.DynamicViscosity mu300 "Dilute-gas viscosity at 300 K";
    Real mu_n "mu = mu300 (T/300)^mu_n";
    SI.ThermalConductivity lam300 "Dilute-gas conductivity at 300 K";
    Real lam_n "lambda = lam300 (T/300)^lam_n";
    Real Vd "Fuller diffusion volume";
  end Species;

  package Data "Species data (critical constants from CoolProp reference EOS)"
    extends Modelica.Icons.Package;
    constant Species H2O(name="H2O", Tc=647.096000, pc=22064000.000, omega=0.344292, M=0.01801527,
      cp={3.507378200e+01, -1.700804413e-02, 4.872114609e-05, -2.819015010e-08}, mu300=9.741946e-06, mu_n=1.111473, lam300=1.847680e-02, lam_n=1.268472, Vd=13.1);
    constant Species N2(name="N2", Tc=126.192000, pc=3395800.000, omega=0.037200, M=0.02801348,
      cp={2.988532534e+01, -5.245931256e-03, 8.695609566e-06, 1.145246165e-09}, mu300=1.785723e-05, mu_n=0.737039, lam300=2.594097e-02, lam_n=0.795125, Vd=18.5);
    constant Species O2(name="O2", Tc=154.599390, pc=5046410.521, omega=0.022200, M=0.03199880,
      cp={3.136944195e+01, -2.212258661e-02, 6.450703373e-05, -4.273723568e-08}, mu300=2.065887e-05, mu_n=0.768306, lam300=2.647045e-02, lam_n=0.863746, Vd=16.3);
    constant Species CO2(name="CO2", Tc=304.128200, pc=7377298.373, omega=0.223940, M=0.04400980,
      cp={1.803226160e+01, 8.527468232e-02, -8.120208469e-05, 3.410988410e-08}, mu300=1.502010e-05, mu_n=0.919980, lam300=1.676225e-02, lam_n=1.330813, Vd=26.9);
    constant Species CH4(name="CH4", Tc=190.564003, pc=4599200.474, omega=0.011420, M=0.01604280,
      cp={3.884990893e+01, -7.574087203e-02, 2.727947429e-04, -1.813276228e-07}, mu300=1.114477e-05, mu_n=0.822671, lam300=3.418039e-02, lam_n=1.339174, Vd=25.14);
    constant Species Air(name="Air", Tc=132.530600, pc=3786000.000, omega=0.033500, M=0.02896546,
      cp={3.011215378e+01, -8.730398684e-03, 2.030327450e-05, -8.055462394e-09}, mu300=1.854672e-05, mu_n=0.748084, lam300=2.638230e-02, lam_n=0.817300, Vd=19.7);
  end Data;

  // ---------------------------------------------------------------- ideal-gas parts
  function hIdeal "Ideal-gas molar enthalpy of each species, J/mol, zero at 298.15 K"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Species sp[:];
    output Real h[size(sp, 1)];
  protected
    constant Real T0 = 298.15;
  algorithm
    for i in 1:size(sp, 1) loop
      h[i] := sp[i].cp[1]*(T - T0) + sp[i].cp[2]/2*(T^2 - T0^2) + sp[i].cp[3]/3*(T^3 - T0^3) + sp[i].cp[4]/4*(T^4 - T0^4);
    end for;
  end hIdeal;

  function cpIdeal "Ideal-gas molar cp of each species, J/(mol K)"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Species sp[:];
    output Real cp[size(sp, 1)];
  algorithm
    for i in 1:size(sp, 1) loop
      cp[i] := sp[i].cp[1] + sp[i].cp[2]*T + sp[i].cp[3]*T^2 + sp[i].cp[4]*T^3;
    end for;
  end cpIdeal;

  // ---------------------------------------------------------------- Peng-Robinson
  function prParams "Peng-Robinson mixture parameters (van der Waals one-fluid mixing rules)"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real y[:] "Mole fractions";
    input Species sp[size(y, 1)];
    input Real kij[size(y, 1), size(y, 1)] "Binary interaction parameters";
    output Real a "Mixture a, Pa m6/mol2";
    output Real b "Mixture b, m3/mol";
    output Real dadT "da/dT";
    output Real sumya[size(y, 1)] "sum_j y_j a_ij";
    output Real bi[size(y, 1)];
  protected
    Integer n = size(y, 1);
    Real ai[size(y, 1)];
    Real dai[size(y, 1)];
    Real kap;
    Real sq;
    Real aij;
  algorithm
    for i in 1:n loop
      kap := 0.37464 + 1.54226*sp[i].omega - 0.26992*sp[i].omega^2;
      sq := 1 + kap*(1 - sqrt(T/sp[i].Tc));
      ai[i] := 0.45724*R^2*sp[i].Tc^2/sp[i].pc*sq^2;
      dai[i] := -0.45724*R^2*sp[i].Tc^2/sp[i].pc*kap*sq/sqrt(T*sp[i].Tc);
      bi[i] := 0.07780*R*sp[i].Tc/sp[i].pc;
    end for;
    a := 0; dadT := 0; b := 0;
    for i in 1:n loop
      sumya[i] := 0;
      b := b + y[i]*bi[i];
      for j in 1:n loop
        aij := (1 - kij[i, j])*sqrt(ai[i]*ai[j]);
        sumya[i] := sumya[i] + y[j]*aij;
        a := a + y[i]*y[j]*aij;
        dadT := dadT + y[i]*y[j]*(1 - kij[i, j])*0.5*sqrt(ai[i]*ai[j])*(dai[i]/ai[i] + dai[j]/ai[j]);
      end for;
    end for;
  end prParams;

  function cubicRoots "Largest and smallest real roots of Z^3 + c2 Z^2 + c1 Z + c0 = 0"
    extends Modelica.Icons.Function;
    input Real c2;
    input Real c1;
    input Real c0;
    output Real zMax;
    output Real zMin;
    output Integer nRoots;
  protected
    Real pp; Real qq; Real disc; Real u; Real v; Real r; Real phi; Real t[3]; Real f; Real df;
  algorithm
    pp := c1 - c2^2/3;
    qq := 2*c2^3/27 - c2*c1/3 + c0;
    disc := (qq/2)^2 + (pp/3)^3;
    if abs(pp) < 1e-14 and abs(qq) < 1e-14 then
      zMax := -c2/3;
      zMin := zMax;
      nRoots := 1;
    elseif disc > 0 then
      u := -qq/2 + sqrt(disc);
      v := -qq/2 - sqrt(disc);
      zMax := sign(u)*abs(u)^(1/3) + sign(v)*abs(v)^(1/3) - c2/3;
      zMin := zMax;
      nRoots := 1;
    else
      r := sqrt(-pp/3);
      phi := acos(max(-1, min(1, 3*qq/(2*pp)*sqrt(-3/pp))))/3;
      for k in 0:2 loop
        t[k + 1] := 2*r*cos(phi - 2*Modelica.Constants.pi*k/3) - c2/3;
      end for;
      zMax := max(t);
      zMin := min(t);
      nRoots := 3;
    end if;
    // two Newton polishing steps on the vapour root
    for k in 1:2 loop
      f := ((zMax + c2)*zMax + c1)*zMax + c0;
      df := (3*zMax + 2*c2)*zMax + c1;
      if abs(df) > 1e-12 then
        zMax := zMax - f/df;
      end if;
    end for;
  end cubicRoots;

  function gasState "Compressibility, fugacity coefficients and enthalpy departure of a gas mixture"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure p;
    input Real y[:];
    input Species sp[size(y, 1)];
    input Real kij[size(y, 1), size(y, 1)];
    input EOS eos;
    output Real Z "Compressibility factor (vapour root)";
    output Real lnphi[size(y, 1)] "Fugacity coefficients, ln";
    output Real hDep(unit="J/mol") "Enthalpy departure H - H_ideal";
    output Boolean liquidStable "true if the liquid-like root has lower Gibbs energy (condensation)";
  protected
    Real a; Real b; Real dadT; Real sumya[size(y, 1)]; Real bi[size(y, 1)];
    Real A; Real B; Real zMin; Integer nR; Real L; Real lnphiL[size(y, 1)]; Real LL;
    constant Real s2 = sqrt(2);
  algorithm
    if eos == EOS.IdealGas then
      Z := 1;
      lnphi := zeros(size(y, 1));
      hDep := 0;
      liquidStable := false;
    else
      (a, b, dadT, sumya, bi) := prParams(T, y, sp, kij);
      A := a*p/(R*T)^2;
      B := b*p/(R*T);
      (Z, zMin, nR) := cubicRoots(-(1 - B), A - 3*B^2 - 2*B, -(A*B - B^2 - B^3));
      L := log((Z + (1 + s2)*B)/(Z + (1 - s2)*B));
      for i in 1:size(y, 1) loop
        lnphi[i] := bi[i]/b*(Z - 1) - log(Z - B) - A/(2*s2*B)*(2*sumya[i]/a - bi[i]/b)*L;
      end for;
      hDep := R*T*(Z - 1) + (T*dadT - a)/(2*s2*b)*L;
      liquidStable := false;
      if nR == 3 and zMin > B*1.0001 and abs(Z - zMin) > 1e-6 then
        LL := log((zMin + (1 + s2)*B)/(zMin + (1 - s2)*B));
        for i in 1:size(y, 1) loop
          lnphiL[i] := bi[i]/b*(zMin - 1) - log(zMin - B) - A/(2*s2*B)*(2*sumya[i]/a - bi[i]/b)*LL;
        end for;
        liquidStable := y*lnphiL < y*lnphi;
      end if;
    end if;
  end gasState;

  function gasEnthalpy "Molar enthalpy of a gas mixture (ideal part + departure), J/mol"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure p;
    input Real y[:];
    input Species sp[size(y, 1)];
    input Real kij[size(y, 1), size(y, 1)];
    input EOS eos;
    output Real h;
  protected
    Real Z; Real lnphi[size(y, 1)]; Real hDep; Boolean liq;
  algorithm
    (Z, lnphi, hDep, liq) := gasState(T, p, y, sp, kij, eos);
    h := y*hIdeal(T, sp) + hDep;
  end gasEnthalpy;

  function gasTemperature "Temperature from molar enthalpy (Newton)"
    extends Modelica.Icons.Function;
    input Real h;
    input SI.AbsolutePressure p;
    input Real y[:];
    input Species sp[size(y, 1)];
    input Real kij[size(y, 1), size(y, 1)];
    input EOS eos;
    input SI.Temperature Tguess;
    output SI.Temperature T;
  protected
    Real f; Real fp;
  algorithm
    T := min(max(Tguess, 200), 800);
    for it in 1:40 loop
      f := gasEnthalpy(T, p, y, sp, kij, eos) - h;
      // slope: ideal-gas cp (the departure contributes little to dh/dT away from the critical point)
      fp := max(y*cpIdeal(T, sp), 1);
      T := min(max(T - max(min(f/fp, 30), -30), 200), 800);
      if abs(f) < 1e-7*max(100, abs(h)) then
        break;
      end if;
    end for;
  end gasTemperature;

  // ---------------------------------------------------------------- gas transport properties
  function gasViscosity "Wilke mixing of dilute-gas viscosities, optional Jossi-Stiel-Thodos dense-gas correction"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real y[:];
    input Species sp[size(y, 1)];
    input Real rho_molar(unit="mol/m3") "Molar density (for the dense-gas correction)";
    input Boolean denseCorrection;
    output SI.DynamicViscosity mu;
  protected
    Integer n = size(y, 1);
    Real mui[size(y, 1)];
    Real Phi; Real den;
    Real Tcm; Real pcm; Real Mm; Real wm; Real Zc; Real rr; Real xi; Real res;
  algorithm
    for i in 1:n loop
      mui[i] := sp[i].mu300*(T/300)^sp[i].mu_n;
    end for;
    mu := 0;
    for i in 1:n loop
      den := 0;
      for j in 1:n loop
        Phi := (1 + sqrt(mui[i]/mui[j])*(sp[j].M/sp[i].M)^0.25)^2/sqrt(8*(1 + sp[i].M/sp[j].M));
        den := den + y[j]*Phi;
      end for;
      mu := mu + y[i]*mui[i]/den;
    end for;
    if denseCorrection then
      // Kay's rule pseudo-critical constants; offset removed so the correction vanishes at zero density
      Tcm := y*sp.Tc; pcm := y*sp.pc; Mm := y*sp.M; wm := y*sp.omega;
      Zc := 0.291 - 0.080*wm;
      rr := rho_molar/(pcm/(Zc*R*Tcm));
      xi := Tcm^(1/6)*(Mm*1000)^(-0.5)*(pcm/101325)^(-2/3);
      res := (0.10230 + 0.023364*rr + 0.058533*rr^2 - 0.040758*rr^3 + 0.0093324*rr^4)^4 - 0.10230^4;
      mu := mu + res/xi*1e-3;
    end if;
  end gasViscosity;

  function gasConductivity "Wassiljewa / Mason-Saxena mixing of dilute-gas conductivities"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real y[:];
    input Species sp[size(y, 1)];
    output SI.ThermalConductivity lam;
  protected
    Integer n = size(y, 1);
    Real li[size(y, 1)]; Real mui[size(y, 1)]; Real Phi; Real den;
  algorithm
    for i in 1:n loop
      li[i] := sp[i].lam300*(T/300)^sp[i].lam_n;
      mui[i] := sp[i].mu300*(T/300)^sp[i].mu_n;
    end for;
    lam := 0;
    for i in 1:n loop
      den := 0;
      for j in 1:n loop
        Phi := (1 + sqrt(mui[i]/mui[j])*(sp[j].M/sp[i].M)^0.25)^2/sqrt(8*(1 + sp[i].M/sp[j].M));
        den := den + y[j]*Phi;
      end for;
      lam := lam + y[i]*li[i]/den;
    end for;
  end gasConductivity;

  function binaryDiffusivity "Fuller-Schettler-Giddings binary diffusivity, m2/s"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure p;
    input Species a;
    input Species b;
    output SI.DiffusionCoefficient D;
  algorithm
    D := 1.0e-7*T^1.75*sqrt(1/(a.M*1000) + 1/(b.M*1000))/((p/101325)*(a.Vd^(1/3) + b.Vd^(1/3))^2);
  end binaryDiffusivity;

  function mixtureDiffusivity "Effective diffusivity of each species in the mixture (Wilke), m2/s"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure p;
    input Real y[:];
    input Species sp[size(y, 1)];
    output Real Dm[size(y, 1)];
  protected
    Integer n = size(y, 1); Real s;
  algorithm
    for i in 1:n loop
      if n == 1 then
        Dm[i] := binaryDiffusivity(T, p, sp[i], sp[i]);
      else
        s := 0;
        for j in 1:n loop
          if j <> i then
            s := s + max(y[j], 1e-12)/binaryDiffusivity(T, p, sp[i], sp[j]);
          end if;
        end for;
        Dm[i] := max(1 - y[i], 1e-12)/s;
      end if;
    end for;
  end mixtureDiffusivity;

  // ---------------------------------------------------------------- liquid water and NaCl solution
  package Liquid "Water (fits to IAPWS via CoolProp, 0-100 degC) and aqueous NaCl"
    extends Modelica.Icons.Package;

    function rhoWater "Saturated liquid water density, kg/m3 (max error 0.005 %)"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      output SI.Density rho;
    protected
      Real t = T - 273.15;
    algorithm
      rho := 9.998474284e+02 + 4.882360130e-02*t - 7.420265489e-03*t^2 + 4.029329111e-05*t^3 - 1.250120998e-07*t^4;
    end rhoWater;

    function muWater "Liquid water viscosity, Pa s (max error 0.23 %)"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      output SI.DynamicViscosity mu;
    protected
      Real t = T - 273.15;
    algorithm
      mu := exp(-6.327220529e+00 - 3.389748327e-02*t + 2.833410947e-04*t^2 - 1.879511026e-06*t^3 + 5.895287988e-09*t^4);
    end muWater;

    function lamWater "Liquid water thermal conductivity, W/(m K) (max error 0.04 %)"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      output SI.ThermalConductivity lam;
    protected
      Real t = T - 273.15;
    algorithm
      lam := 5.558401398e-01 + 2.469862337e-03*t - 2.048006875e-05*t^2 + 1.197642636e-07*t^3 - 4.071511037e-10*t^4;
    end lamWater;

    function cpWater "Liquid water cp, J/(kg K) (max error 0.04 %)"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      output SI.SpecificHeatCapacity cp;
    protected
      Real t = T - 273.15;
    algorithm
      cp := 4.218111375e+03 - 2.811244005e+00*t + 6.902589782e-02*t^2 - 6.847910967e-04*t^3 + 2.741301280e-06*t^4;
    end cpWater;

    function hfg "Latent heat of vaporization, J/kg (max error 0.001 %)"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      output SI.SpecificEnthalpy h;
    protected
      Real t = T - 273.15;
    algorithm
      h := 2.500905632e+06 - 2.374643443e+03*t + 5.212845056e-01*t^2 - 1.224197504e-02*t^3;
    end hfg;

    function molality "NaCl molality from salt mass fraction"
      extends Modelica.Icons.Function;
      input Real w_s "kg salt / kg solution";
      output Real m(unit="mol/kg");
    algorithm
      m := w_s/(0.058443*(1 - w_s));
    end molality;

    function osmoticCoefficient "Pitzer model for NaCl, 25 degC parameters (0.2 % vs Robinson-Stokes to 6 mol/kg)"
      extends Modelica.Icons.Function;
      input Real m(unit="mol/kg");
      output Real phi;
    protected
      Real sI;
    algorithm
      sI := sqrt(max(m, 0));
      phi := 1 - 0.3915*sI/(1 + 1.2*sI) + m*(0.0765 + 0.2664*exp(-2*sI)) + m^2*0.00127;
    end osmoticCoefficient;

    function waterActivity "Water activity of a NaCl solution"
      extends Modelica.Icons.Function;
      input Real w_s;
      output Real a_w;
    protected
      Real m;
    algorithm
      m := molality(w_s);
      a_w := exp(-2*m*0.018015*osmoticCoefficient(m));
    end waterActivity;

    function osmoticPressure "Osmotic pressure of a NaCl solution, Pa: pi = -(R T / V_w) ln a_w"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      input Real w_s;
      output SI.Pressure pi;
    algorithm
      pi := -R*T*rhoWater(T)/0.018015*log(waterActivity(w_s));
    end osmoticPressure;

    function rhoSolution "NaCl solution density: water + 0.75 kg/m3 per g/kg salt (seawater fit)"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      input Real w_s;
      output SI.Density rho;
    algorithm
      rho := rhoWater(T) + 0.75*1000*w_s;
    end rhoSolution;

    function muSolution "NaCl solution viscosity: water x (1 + 0.00226 per g/kg)"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      input Real w_s;
      output SI.DynamicViscosity mu;
    algorithm
      mu := muWater(T)*(1 + 2.26*w_s);
    end muSolution;

    function cpSolution "NaCl solution cp: water x (1 - 0.0013 per g/kg)"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      input Real w_s;
      output SI.SpecificHeatCapacity cp;
    algorithm
      cp := cpWater(T)*(1 - 1.3*w_s);
    end cpSolution;

    function D_NaCl "NaCl diffusivity in water, m2/s: 1.48e-9 at 25 degC, Stokes-Einstein T scaling"
      extends Modelica.Icons.Function;
      input SI.Temperature T;
      output SI.DiffusionCoefficient D;
    algorithm
      D := 1.48e-9*(T/298.15)*(muWater(298.15)/muWater(T));
    end D_NaCl;
  end Liquid;

  annotation (Documentation(info="<html><p>Gas properties: Peng-Robinson (default) or ideal gas, selected with
<code>EOS</code>. Peng-Robinson Z is within 2.5 % of CoolProp reference EOS for CO2, CH4 and N2 up to 100 bar
(see validation/check_media.py). Liquid properties are polynomial fits to IAPWS-95 (via CoolProp) for 0-100 degC;
NaCl activity from the Pitzer model. Peng-Robinson is not used for liquids because it is inaccurate for liquid
water density.</p></html>"));
end Media;
