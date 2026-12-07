""" 
Functions to simplify setup of the scenarios for the INARI project
"""

import sys;
sys.path.append("../../../build-cmake/cpp/python_binding/");
import numpy as np
import pandas as pd
import timeit
import matplotlib
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1 import make_axes_locatable
import pandas as pd
from mpi4py import MPI; comm = MPI.COMM_WORLD; rank = comm.Get_rank(); max_rank = comm.Get_size()

from rosi_richards5c_cyl import Richards5CCylFoamAna as RichardsNCCylFoam # C++ part (Dumux binding)
from richards_no_mpi import RichardsNoMPIWrapper  # Python part of cylindrcial model (a single cylindrical model is not allowed to run in parallel)
from rosi_richards5c import Richards5CSPILUAna as RichardsNCSP  # C++ part (Dumux binding), macroscopic soil model
from richards import RichardsWrapper  # Python part, macroscopic soil model
from functional.phloem_flux import PhloemFluxPython  # root system Python hybrid solver


import plantbox as pb  # CPlantBox
import functional.van_genuchten as vg
from functional.xylem_flux import *
from datetime import *
import plantParameters
from helpfull import *
from PhloemPhotosynthesis import *
#import weatherFunctions
import evapotranspiration as evap
from scipy import interpolate


SOIL_TYPES = ('loam', 'sand')
FACTORS = ('sorption', 'roots', 'exudation', 'soilprops')


def resolve_scenario(soil_type, sorption_from=None, roots_from=None,
                     exudation_from=None, soilprops_from=None):
    """ Decide which soil's parameter set is used for each swappable factor.
        @param soil_type: 'loam' or 'sand', the soil of the simulation (default for every factor)
        @param *_from: None (= soil_type) or the soil whose parameters to use for that factor:
            sorption  : clay/silt-dependent sorption capacity (k_clay_silt in getBiochemParam)
            roots     : root architecture xml (RS_optimized_field_<soil>.xml), root hydraulic
                        conductivities (kr, kx), transpiration and net infiltration (LAI of that root system)
            exudation : prescribed exudation rates
            soilprops : van Genuchten parameters + initial water potential file + sand regularisation
        Not swapped, always tied to soil_type: the sorption rates kads / kdes.
        @return dict factor -> 'loam' or 'sand'
    """
    requested = {'sorption': sorption_from, 'roots': roots_from,
                 'exudation': exudation_from, 'soilprops': soilprops_from}
    if soil_type not in SOIL_TYPES:
        raise ValueError("soil_type must be one of " + str(SOIL_TYPES) + ", got " + str(soil_type))
    origin = {}
    for factor in FACTORS:
        value = requested[factor] or soil_type
        if value not in SOIL_TYPES:
            raise ValueError(factor + " origin must be one of " + str(SOIL_TYPES) + ", got " + str(value))
        origin[factor] = value
    return origin


def getBiochemParam(s,soil_type, sorp, diff, decay):    
    """ define TraiRhizo biochemical parameters 
        @param: the dumux soil object
        @ param: index of the TraiRhizo parameter set to use
        
    """
    s.doSimpleReaction = 1 #only diffusion, decay, sorption and not Mona's complete model 
    s.molarMassC = 12.011
    s.mg_per_molC = s.molarMassC * 1000.
    s.Ds = plantParameters.DiffusionParams(diff)  #m^2/s
    
    decay_params = plantParameters.DecayParams(decay)
    s.vmax_decay = decay_params['Vmax'] #mol C / m^3 scv / s #max decay rate from Nideggen et al. 
    s.km_decay = decay_params['Km'] #mol C / m^3 scv #michaelis constant from Nideggen et al. 
    
    if s.doAds:
        # kads = 1e1 #2.86e-04 #7.07e+02 # m3/kgC/yr, see 10.1016/j.soilbio.2020.107912, A.3
        # kads = 1e1 #2.86e-04 #7.07e+02 # m3/kgC/yr, see 10.1016/j.soilbio.2020.107912, A.3
        # kdes =  1e3 #1.67e-01 #1.63e+03 # [1/yr] see 10.1016/j.soilbio.2020.107912, A.3
        kd_values = plantParameters.SorptionParams(sorp)
        kads = kd_values['kads']  #[cm^3 water/mol C/d] optimized from doi: 10.1111/j.1365-2389.2010.01244.x
        kdes = kd_values['kdes']  #[1/d]             
        k_clay_silt = {}
        k_clay_silt[0] = 0.67
        k_clay_silt[1] = 0.082
                                                                 
        s.kads = kads # [cm3 water/mol C/d]
        s.kdes = kdes  # [1/d]
        s.Qmmax = k_clay_silt[soil_type] * 0.079 # max ratio gOC-gmineral soil, see 10.1016/j.soilbio.2020.107912
        # [g OC / g mineral soil] * [g mineral soil/ cm3 bulk soil] *[ mol C/g C]
        CSSmax_ = s.Qmmax * s.bulkMassDensity_gpercm3*(1/s.molarMassC)
        s.CSSmax = CSSmax_ # mol C/cm3 bulk soil
        #s.CSSmax = s.Qmmax * s.bulkDensity_m3 / 1e6 # mol OC/mol soil * [mol soil/m3] * [m3/cm3] =  mol/cm3
    else: 
        s.CSSmax = 0.
        s.alpha = 0.
        s.css1Function = 0
        s.kads = 1
        s.kdes = 1
    
    s.css1Function = 9 # 5: instantaneous, 9: PDE adsorption

    assert (( s.css1Function == 5) or ( s.css1Function == 9))

    
    
    return s

def setBiochemParam(s):
    """ send the TraiRhizo biochemical parameters to dumux
        @param: the dumux soil object
    """
    s.setParameter( "Soil.doSimpleReaction", str(s.doSimpleReaction))
    s.setParameter( "Soil.css1Function", str(s.css1Function))

    #diffusion
    s.setParameter("1.Component.LiquidDiffusionCoefficient", str(s.Ds)) #m^2/s
    
    #decay
    s.setParameter("Soil.vmax_decay", str(s.vmax_decay)) #mol C / m^3 scv / s 
    s.setParameter("Soil.km_decay", str(s.km_decay)) #mol C / m^3 scv
   

    #sorption
    s.setParameter("Soil.CSSmax", str(s.CSSmax)) #[mol/cm3] 
    s.setParameter("Soil.kads", str(s.kads)) #[cm3/mol/d]
    s.setParameter("Soil.kdes", str(s.kdes))  #[1/d]
    
    
    if s.dimWorld == 3:
        # 1 == True
        # if we define a source or sink for the cell 
        # (from the results of the 1d models),
        # do not compute on top of biochemical reactions in dumux
        s.setParameter("Problem.reactionExclusive", "1")
    
    return s

    
def getCSSatEq(s, CSW):
    """ @return concentration of adsobed carbon in the soil
        according to @param CSW [mol C / cm3 water], the concentration
        of small solutes in the soil water
        @param: s the dumux soil object
    """
    return  (s.kads * CSW * s.CSSmax)/(s.kads * CSW + s.kdes) #kd*CSW

'''
Ct =  (s.kads * CSW * s.CSSmax)/(s.kads * CSW + s.kdes) + CSW * theta
(Ct -  CSW * theta)(s.kads * CSW + s.kdes) = s.kads * CSW * s.CSSmax
Ct * s.kads * CSW + Ct * s.kdes - CSW * theta * s.kads * CSW - CSW * theta *  s.kdes - s.kads * CSW * s.CSSmax = 0
 - CSW * theta * s.kads * CSW - CSW *  - s.kads * CSW * s.CSSmax = 0
(Ct * s.kdes) + CSW (Ct * s.kads - theta *  s.kdes -  s.kads * s.CSSmax) -  CSW**2 * (theta * s.kads) = 0

if no ads: (Ct * s.kdes) = CSW * theta *  s.kdes


'''
    
def getCSWfromC_total(s, C_total, theta, verbose):
    """
    Compute the dissolved concentration C_SW (mol/cm3 water)
    from total concentration C_total (mol/cm3 soil),
    using equilibrium adsorption.

    Parameters:
    - C_total: float, total concentration [mol/cm3 soil]
    - kads: float, adsorption rate constant [cm3 water / mol]
    - kdes: float, desorption rate constant [dimensionless]
    - CSSmax: float, max sorption site capacity [mol/cm3 soil]

    Returns:
    - C_SW: float, dissolved concentration [mol/cm3 water]
    """
    a = s.kads
    d = s.kdes
    Cmax = s.CSSmax
    Ct = C_total
    if (a == 0) or (Cmax == 0) or (s.css1Function == 9): # no adsorption
        return C_total/theta
    
    # Coefficients for the quadratic equation: A*C^2 + B*C + C0 = 0
    A = theta * a
    B = -a * Ct + theta * d + a * Cmax
    C0 = -Ct * d

    discriminant = B**2 - 4 * A * C0
    
    if isinstance(discriminant, numbers.Number):
        if discriminant < 0:
            raise ValueError("getCSWfromC_total: No real solution exists for the given parameters (discriminant < 0).")
        if A == 0:
            raise ValueError("getCSWfromC_total: No real solution exists for the given parameters (A == 0).")
    else:
        if min(discriminant) < 0:
            raise ValueError("getCSWfromC_total: No real solution exists for the given parameters (discriminant < 0).")
    if verbose:
        print('getCSWfromC_total_within',A,B, C0,'discriminant',discriminant,'root', (-B + discriminant**0.5) / (2 * A) )
    # Only the positive root is physically meaningful
    csw = (-B + discriminant**0.5) / (2 * A)
    css = getCSS(s,csw)
    if C_total != 0:
        error = abs(C_total -csw *theta - css )
        if ((error/C_total*100 > 0.1)) and (error > 1e-16):
            print('issue getCSWfromC_total_within',
                  'error',abs(C_total -csw *theta - css )/C_total*100,
                  'Ctotal',C_total,'csw',csw ,'theta',theta , 'css',css )
            raise Exception
    return (-B + discriminant**0.5) / (2 * A)

def setIC3D(s, soil_type, ICcc = None):
    return setIC(s, soil_type, ICcc)

def setIC(s, soil_type, ICcc = None):
    """ Defined the initial concentraition of the solutes
        [mol C / cm3 water] for disolved solutes and [mol C / cm3 scv]
        for solutes in the soil phase
        @param: s the dumux soil object
        @param: soil_Type, 0 = loam, 1 = sand
        @param: ICcc (optional) predefined initial conditions
    """
    if ICcc is None:
    
        C_S = 0 # exudates
        C_L = 0 # mucilage

        # concentraiton of adsobed C_S
        s.CSS_init  = getCSSatEq(s, C_S) #mol C/ cm3 scv
        
            
        unitConversion = 1.0e6 # mol/cm3  => mol/m3 
        addedVar = 1. * float(s.doSoluteFlow) # empirical factor
        s.CSW_init = C_S * unitConversion
        s.ICcc = np.array([C_S *unitConversion*addedVar,
                           #C_L *unitConversion*addedVar, mucilage, currently not included
                           s.CSS_init *unitConversion*addedVar,
                           0. # decay
                           ])# in mol/m3 water or mol/m3 scv
        if rank == 0:
            print('init s.ICcc', s.ICcc)
    else:
        s.ICcc = ICcc
    
    for i in range(s.numSoluteComp):
        #mol/m3 to mol/mol
        molarC = s.ICcc[i] / s.phaseDensity(isDissolved = (i < s.numDissolvedSoluteComp)) 
        s.setParameter( "Soil.IC.C"+str(i+1), str(molarC ))# send data to dumux
    return s


def setDefault(s):
    """ Defined some usefull default parameters
    """
    molarMassWat = 18. # [g/mol]
    densityWat = 1. #[g/cm3]
    # [mol/cm3] = [g/cm3] /  [g/mol] 
    molarDensityWat =  densityWat / molarMassWat # [mol/cm3] 
    s.molarDensityWat = molarDensityWat

    # low MaxRelativeShift == higher precision in dumux
    s.setParameter("Problem.dobioChemicalReaction",str(s.doBioChemicalReaction))
    s.setParameter("Problem.doDecay",str(s.doDecay))
    s.setParameter("Problem.verbose", "0")
    s.setParameter("Newton.Verbosity", "0") 
    
    # force solute mole fraction > 0 and water in possible pressure ranges
    s.setParameter("Newton.EnableChop", "true")
    
    # UpwindWeight = 1, better when we have high solute gradient.
    # UpwindWeight = 0.5, better when have high water flow and low solute gradient
    s.setParameter("Flux.UpwindWeight", "1")#very important because we get high solute gradient.
    

    s.EnableResidualCriterion = False
    s.setParameter("Newton.EnableResidualCriterion", 
                     str( s.EnableResidualCriterion ))
    s.EnableAbsoluteResidualCriterion = False
    s.setParameter("Newton.EnableAbsoluteResidualCriterion", 
                     str( s.EnableAbsoluteResidualCriterion ))
    s.SatisfyResidualAndShiftCriterion = False
    s.setParameter("Newton.SatisfyResidualAndShiftCriterion",
                     str( s.SatisfyResidualAndShiftCriterion) )  
    s.MaxTimeStepDivisions = 100
    s.setParameter("Newton.MaxTimeStepDivisions",
                     str( s.MaxTimeStepDivisions) )  
    s.MaxSteps = 50
    s.setParameter("Newton.MaxSteps",
                     str( s.MaxSteps) )  
    s.setParameter("Newton.MaxRelativeShift", str(s.MaxRelativeShift))
    
    return s
    
def vg_SPP(i = int(1)):
    """ Van Genuchten parameter, called by maize()  """  
    soil = {}
    # theta_r, theta_s, alpha, n, Ks                    
    soil[0] = [0.1, 0.411, 0.05, 1.389, 441]   #fit to 50 day data only
    soil[1] = [0.038, 0.337, 0.1, 1.459, 1174] #fit to 50 day data only
               
    return soil[i]
    

def getSoilTextureAndShape(res, soil_= 'loam'):  
    """ soil shape and texture data
        to adapt according to the soil represented
    """
    # min_b = np.array([-3./2, -3./2, -5.]) # np.array( [5, 5, 0.] )
    # max_b =np.array( [3./2, 3./2, 0.]) #  np.array([-5, -5, -5.])
    # cell_number = np.array([3,3,5]) #  [2,1,1])#np.array( [1,1,1]) # 1cm3
    # area = 3*3

    if res == 1: 
        min_b = np.array([-20/2, -45/2, -74.]) # np.array( [5, 5, 0.] )
        max_b =np.array( [20/2, 45/2, 0.]) #  np.array([-5, -5, -5.])
        cell_number = np.array([20,45,74]) # np.array( [3,12,40]) #np.array( [1,1,1]) # 1cm3
        area = 20 * 45  # cm2 45
    elif res == -1: 
        min_b = np.array([-1e3, -1e3, -2.]) # np.array( [5, 5, 0.] )
        max_b =np.array( [1e3, 1e3, 0.]) #  np.array([-5, -5, -5.])
        cell_number = np.array([1,1,1]) # np.array( [3,12,40]) #np.array( [1,1,1]) # 1cm3
        area = (max_b[0] - min_b[0]) * (max_b[1] - min_b[1])   # cm2 
    elif res == 2: 
        min_b = np.array([-20/2, -44/2, -74.])
        max_b =np.array( [20/2, 44/2, 0.]) 
        cell_number = np.array([10,22,37]) 
        area = 20 * 44  # cm2 45 
    elif res == 4: 
        min_b = np.array([-20/2, -44/2, -72.])
        max_b =np.array( [20/2, 44/2, 0.]) 
        cell_number = np.array([5,11,18]) 
        area = 20 * 44  # cm2 45        
    elif res == 5: 
        min_b = np.array([-20/2, -45/2, -75.])
        max_b =np.array( [20/2, 45/2, 0.]) 
        cell_number = np.array([4,9,15])
        area = 20 * 45  # cm2 45
    else: 
        print('Wrong resolution chosen') 
    
    solidDensity = 2650 # [kg/m^3 solid] #taken from google docs TraiRhizo
    solidMolarMass = 60.08e-3 # [kg/mol] 
    # theta_r, theta_s, alpha, n, Ks   
    
    if soil_ == "loam":
        i = 0
    else:
        i = 1
        
    soilVG = vg_SPP(i)
    
    Kc_value = np.array([1,1,1,1.2,1.2])
    Kc_days = np.array([0,42,63,98,154])
    
    # Daily values: day 0 to day 154        
    days = np.arange(0, Kc_days[-1]+1)
                              
                          
    Kc_daily = np.interp(days, Kc_days, Kc_value)

    # Hourly values: 24 hours per day
    hours = np.arange(0, Kc_days[-1] * 24) / 24
    Kc_hourly = np.interp(hours, Kc_days, Kc_value)
    
    soilTextureAndShape = {'min_b' : min_b,'max_b' : max_b,
                            'area':area,
                            'cell_number':cell_number,
                            "solidDensity":solidDensity,
                            'solidMolarMass': solidMolarMass,
                            'soilVG':soilVG,
                            'Kc':Kc_hourly}
    
    return soilTextureAndShape

def setSoilParam(s, soilTexture):    
    """ save the soil parameters
        @param: the dumux soil object
    """
    s.solidDensity = soilTexture['solidDensity'] #[kg/m^3 solid] 
    s.solidMolarMass = soilTexture['solidMolarMass']# [kg/mol] 
    s.soil =  soilTexture['soilVG'] 
    s.vg_soil = vg.Parameters(s.soil) 
    # [mol / m3 solid] =[kg/m^3 solid] / [kg/mol] 
    s.solidMolDensity = s.solidDensity/s.solidMolarMass
    # [mol / m3 scv] = [mol / m3 solid] * [m3 solid /m3 space]
    s.bulkDensity_m3 = s.solidMolDensity*(1.- s.vg_soil.theta_S)
    s.bulkMassDensity_gpercm3 = s.solidDensity*(1.- s.vg_soil.theta_S)*1000/1e6

    s.setParameter( "Soil.MolarMass", str(s.solidMolarMass))
    s.setParameter( "Soil.solidDensity", str(s.solidDensity))
    s.setVGParameters([s.soil])
    
    return s


def create_soil_model3D(  results_dir ,
                        p_mean_ = -100,paramIndx =0,
                     doAds = True, ICcc = None, doSoluteFlow = True):
    return create_soil_model(results_dir,
                        p_mean_,paramIndx ,
                     noAds , ICcc , doSoluteFlow)

def create_soil_model(initsim, simMax, soilTextureAndShape, results_dir , soil_, sorption_type,diffusion, decomp,
                     doAds = True, ICcc = None, doSoluteFlow = True,
                     doBioChemicalReaction=True, doDecay=True, 
                     MaxRelativeShift = 1e-8, climate_time_offset = 0.,
                     write_static_output = True,
                     sorption_soil = None, soilprops_soil = None, roots_soil = None):
    """
        Creates a soil domain from @param min_b to @param max_b with resolution @param cell_number
        homogeneous domain 
        initial potentials are linear and mean potential is @p_mean_
        @ param: noAds: turn off adsorption?
        @param: paramIndx index of the TraiRhizo parameter set to use
        @param: ICcc (optional) initial concentraiton values for the solute components
        returns soil_model (RichardsWrapper(RichardsSP())) and soil parameter (vg.Parameters)
    """
    # soil_ : soil of the simulation (climate / transpiration).
    # sorption_soil, soilprops_soil: soil whose sorption capacity (clay/silt)
    # or hydraulic properties (VG, initial potential) are used (default: soil_)
    sorption_soil = sorption_soil or soil_
    soilprops_soil = soilprops_soil or soil_
    soil_type = 0 if soil_ == "loam" else 1
    sorption_idx = 0 if sorption_soil == "loam" else 1
    soilprops_idx = 0 if soilprops_soil == "loam" else 1


    if diffusion == 'low': 
        diff = 0
    elif diffusion == 'high': 
        diff = 1
    else: 
        print('no diffusion defined.')
 
    if sorption_type == 'low': 
        sorp = 0
    elif sorption_type == 'medium': 
        sorp = 1
    elif sorption_type == 'high': 
        sorp = 2
    else: 
        print('no sorption type defined.') 

    
    if decomp == 'on': 
        decay = 0
    elif decomp == 'off': 
        decay = 1
    else: 
        print('no diffusion defined.')
        
        
    s = RichardsWrapper(RichardsNCSP())  # water and N solute          
    s.results_dir = results_dir   
    s.pindx = soilprops_idx # index of the VG parameter set (vg_SPP), follows soil properties
    
    s.MaxRelativeShift = MaxRelativeShift # 1e-10
    s.MaxRelativeShift_1DS = MaxRelativeShift / 10.
    
    min_b = soilTextureAndShape['min_b']
    max_b = soilTextureAndShape['max_b']
    cell_number = soilTextureAndShape['cell_number']
    s.cell_size = np.prod((max_b - min_b) / cell_number) # cm3 
    s.setParameter( "Soil.Grid.Cells", s.dumux_str(cell_number))  # send data to dumux
    s.doAds = doAds
    s.doSoluteFlow = doSoluteFlow
    s.doBioChemicalReaction = doBioChemicalReaction
    s.doDecay = doDecay
    
    s.setParameter("Newton.Verbosity", "0") 
    s.initialize() 
    setDefault(s)
    
    setSoilParam(s, soilTextureAndShape)
    getBiochemParam(s,sorption_idx,sorp, diff, decay)
    setBiochemParam(s)
    setIC3D(s, soil_type, ICcc)
    s.isPeriodic = True
    s.createGrid(min_b, max_b, cell_number, s.isPeriodic)  # [cm] 
    s = setupOther(s, soil_, initsim, simMax, soilTextureAndShape,
                   climate_time_offset, write_static_output,
                   soilprops_type = soilprops_soil, roots_type = roots_soil)
    print('s.numSoluteComp',s.numSoluteComp,'numComp',s.numComp,
            'numFluidComp',s.numFluidComp,'numDissolvedSoluteComp',s.numDissolvedSoluteComp,'\n\n\n')
    
    #if rank == 0:
    #    s.base.printParams()
    
    if write_static_output:
        write_file_array("cellVol", np.array(s.getCellVolumes()), directory_ =s.results_dir) # cm3 
        write_file_array("cellIds", np.array(s.cellIndices), directory_ =s.results_dir) # cm3
    
    return s
    

def setupOther(s, soil_type, initsim, simMax,soilTextureAndShape,
               climate_time_offset = 0., write_static_output = True,
               soilprops_type = None, roots_type = None):
    """ define remaining soil parameters 
        soil_type: soil of the simulation
        roots_type: root system whose LAI is used for evaporation / net infiltration (default: soil_type),
                    consistent with the transpiration of create_mapped_rootsystem
        soilprops_type: soil whose initial potential and regularisation are used (default: soil_type)
    """ 
    soilprops_type = soilprops_type or soil_type
    roots_type = roots_type or soil_type
    
    # climate data 
    cell_number = soilTextureAndShape['cell_number']
    min_b = soilTextureAndShape['min_b']     
    times, net_inf = evap.net_infiltration(roots_type, simMax, soilTextureAndShape['Kc'])
    s.setParameter("SpatialParams.Temperature","293.15") # todo: redefine at each time step?
    
    # BC
    p_mean_ = -100
    if s.dimWorld == 1: # 1d model
        s.setParameter("Soil.IC.P", s.dumux_str(p_mean_))
        s.setInnerBC("fluxCyl",  s.win)  # [cm/day]
        s.setOuterBC("fluxCyl", 0.)
    if s.dimWorld == 3:# 3d model

        if times is not None:
            climate_times = np.asarray(times) - climate_time_offset
            s.setTopBC("atmospheric", 0.5, [climate_times, net_inf])  # 0.5 is dummy value
        else:
            s.setTopBC("noFlux")
        s.setBotBC("noFlux")
    
        for i in range(1, s.numComp):# no flux
            s.setParameter( "Soil.BC.Bot.C"+str(i)+"Type", str(2))
            s.setParameter( "Soil.BC.Top.C"+str(i)+"Type", str(2))
            s.setParameter( "Soil.BC.Bot.C"+str(i)+"Value", str(0)) 
            s.setParameter( "Soil.BC.Top.C"+str(i)+"Value", str(0 ))       
        
    
    # IC  
    s.maxDt =  250./(3600.*24.)
    s.maxDt_1DS = s.maxDt # [s], lower maxDt for 1D models
    s.initializeProblem(s.maxDt)
    
                                 
                                                                     
    if soilprops_type == "sand":
        s.eps_regularization = 1e-10 
        s.setRegularisation(s.eps_regularization, s.eps_regularization) 
    else:
        s.eps_regularization = None # pcEps, krEps
    # s.eps_regularization = None # pcEps, krEps
    #s.setRegularisation(s.eps_regularization, s.eps_regularization) # needs to be l
     
    df = pd.read_csv("../inputDataExudate_anaWater/data/WPfromWC_"+soilprops_type+".csv")  # initial potential
    time = df['time'].loc[:].values
    idx_time = (np.abs(time - initsim)).argmin()
    h_raw = df.iloc[idx_time].values[1:]
    h_raw = np.append(h_raw, h_raw[-1])
    f = interpolate.interp1d([0,10,20,40,60,75,150], h_raw)
    hx = np.arange(0, -min_b[2], -min_b[2]/cell_number[2])
    hy = f(hx)
    h  = np.flip(hy) #cm  
    h = np.repeat(h[:,np.newaxis],cell_number[0],axis=1) #x-axis
    h = np.repeat(h[:,:,np.newaxis],cell_number[1],axis=2) #y-axis
    h = h.flatten()
    # h = np.ones((cell_number[0]*cell_number[1]*cell_number[2]))*-100 #testing
    s.setInitialConditionHead(h)  # cm
    
    # for boundary conditions constantFlow, constantFlowCyl, and atmospheric
    s.wilting_point = -15000
    s.setCriticalPressure(s.wilting_point)  
    s.ddt = 1.e-3  # [day] initial Dumux time step
    s.bulkMassErrorWater_rel = 0.
    s.bulkMassErrorWater_relLim = 0.    
    s.totC3dInit = np.array(s.getTotCContent()).sum() # mol     
    # initial soil water and solute content
    cell_volumes = s.getCellVolumes()  # cm3
    s.buWSoilInit = sum(np.multiply(np.array(s.getWaterContent()), cell_volumes)) # cm3 water
    s.getCSWfromC_total = getCSWfromC_total
    return s


    
def create_mapped_rootsystem(initSim, simMax, ifexu, dt, soil_model, soilTextureAndShape, fname, path, soil_type, stochastic = False, limErr1d3d = 1e-11, replay_time_steps = False,
                           exudation_type = None, roots_type = None):
    """ loads a rmsl file, or creates a rootsystem opening an xml parameter set,  
        and maps it to the soil_model """
    from rhizo_modelsPlant import RhizoMappedSegments  # Helper class for cylindrical rhizosphere models
    min_b = soilTextureAndShape['min_b']
    max_b = soilTextureAndShape['max_b']
    cell_number = soilTextureAndShape['cell_number']
    
    seed = 0
    perirhizalModel = RhizoMappedSegments(soilModel = soil_model, 
                             ms = pb.MappedRootSystem(),
                             limErr1d3dAbs = limErr1d3d, 
                             RichardsNCCylFoam = RichardsNCCylFoam)

    perirhizalModel.ms.setSeed(seed)
    perirhizalModel.ms.readParameters(path + fname)
    params = perirhizalModel.ms.getOrganRandomParameter(pb.root)
    for i in range(0, len(params)): 
            params[i].dx = 1
            params[i].dxMin = 0.5
    
    perirhizalModel.ms.setGeometry(pb.SDF_PlantBox( max_b[0]-min_b[0],  max_b[1]-min_b[1], max_b[2]-min_b[2]))
    perirhizalModel.ms.initializeLB(5,4)
    if replay_time_steps:
        n_steps = int(round(initSim / dt))
        if not np.isclose(n_steps * dt, initSim, rtol=0., atol=1e-10):
            raise ValueError("Restart time must be an integer multiple of the root-growth time step")
        for _ in range(n_steps):
            perirhizalModel.ms.simulate(dt, verbose=False)
    else:
        perirhizalModel.ms.simulate(initSim,verbose= False) #initsim
    plantModel = XylemFluxPython(perirhizalModel.ms)
            
    #perirhizalModel.ms.constantLoc = True
    plantModel.rs.setRectangularGrid(pb.Vector3d(min_b[0], min_b[1], min_b[2]), 
                            pb.Vector3d(max_b[0], max_b[1], max_b[2]),
                            pb.Vector3d(cell_number[0], cell_number[1], cell_number[2]), 
                            cut = False, # do not cut plant segments according to the voxel size
                            noChanges = True) # segments remain in the voxel they first appeared in
    
    #  function that return the index of a given position in the soil grid 
    picker = lambda x, y, z: soil_model.pick_([x,y, z])  
    # maps segments, maps root segements and soil grid indices to each other in both directions
    plantModel.rs.setSoilGrid(picker)
    
    plantModel.wilting_point = -15000.
    # exudation_type: soil whose exudation rates are used (default: soil_type)
    plantModel.exudf = plantParameters.prescribed_exudation(exudation_type or soil_type, ifexu)
    plantModel.exudation_rates = plantParameters.exudation_rates
    # roots_type: root system whose transpiration (LAI) and hydraulic conductivities are used (default: soil_type)
    roots_type = roots_type or soil_type
    plantModel.transpiration = evap.get_transpiration(simMax, soilTextureAndShape['area'], soilTextureAndShape['Kc'], roots_type)
    
    # set kr and kx for root system or plant
    plantParameters.init_conductivities(roots_type, r = plantModel)
    perirhizalModel.set_plantModel(plantModel)
    perirhizalModel.rhizoMassWError_rel = 0.
    perirhizalModel.rhizoMassWError_relLim = 0.
    perirhizalModel.new_soil_solute = np.array([0.])
    
    
    # to get time spent in each part of the code. TODO: currently, does not work well
    plantModel.time_start_global = timeit.default_timer()
    plantModel.time_rhizo_cumul = 0
    plantModel.time_3ds_cumul = 0
    plantModel.time_plant_cumulW = 0
    plantModel.time_plant_cumulS = 0
    plantModel.time_rhizo_i = 0
    plantModel.time_3ds_i = 0
    plantModel.time_plant_cumul = 0
    # cumulative transpiration
    plantModel.TranspirationCumul = 0 # real cumulative transpiration
    plantModel.TranspirationCumul_eval = 0 # cumulative transpiration during period with dinamic soil (for mass balance check)
    # cumulative flow    
    plantModel.seg_fluxesCumul = np.zeros((perirhizalModel.soilModel.numFluidComp, len(plantModel.plant.radii)))
    
    return perirhizalModel, plantModel
    

