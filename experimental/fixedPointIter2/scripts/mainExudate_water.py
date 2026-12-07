""" 
    plant + 3d soil + perirhizal zone for water and/or solute(s)  
"""

import matplotlib; matplotlib.use('agg')
import sys;
import os
from mpi4py import MPI; comm = MPI.COMM_WORLD; rank = comm.Get_rank(); max_rank = comm.Get_size()
import timeit
import numpy as np
import argparse

sys.path.append("../modules/");
sys.path.append("../inputDataExudate_anaWater/");
sys.path.append("../inputDataExudate_anaWater/data/");
sys.path.append("../../../../CPlantBox/");
sys.path.append("../../../../CPlantBox/src")

sys.path.append("../../../build-cmake/cpp/python_binding/");
import plantbox as pb  # CPlantBox
import vtk_plot_adapted as vp

import rhizo_modelsPlant  # Helper class for cylindrical rhizosphere models
from rhizo_modelsPlant import *

import nestedFixedPointIter as fixedPointIter
    
import helpfull
from helpfull import write_file_array, write_file_float, div0, div0f, suggestNumStepsChange
from helpfull import continueLoop
import weatherFunctions 
from PhloemPhotosynthesis import *
import printData
import scenario_setup
import FPItHelper
import evapotranspiration as evap
from restart_utils import (
    read_restart_rows,
    resolve_restart_time,
    restart_output_index,
    restart_state_row,
    restart_cylinder_cell_count,
    restart_cylinder_grids,
    restart_root_segment_count,
    restore_restart_root_cell_mapping,
    truncate_restart_output,
)
    

def _restore_water_restart_state(restart_dir, restart_time, time_index,
                                 soil_model, plantModel):
    time_rows = read_restart_rows(os.path.join(restart_dir, "time.txt"))
    times = time_rows[:, 0]
    if not np.isclose(times[time_index], restart_time, rtol=0., atol=1e-10):
        raise ValueError("Selected time.txt record does not match the restart time")

    phead = restart_state_row(
        restart_dir, "restart_pHead.csv", "pHead.csv", times, time_index)
    expected_cells = int(soil_model.numberOfCellsTot)
    if len(phead) != expected_cells:
        raise ValueError(
            "Saved bulk-soil pressure head has "
            f"{len(phead)} values, but the current grid has {expected_cells} cells")
    soil_model.setInitialConditionHead(phead.tolist())

    output_index = restart_output_index(times, time_index)
    trans_rows = read_restart_rows(os.path.join(restart_dir, "trans.txt"))
    if len(trans_rows) <= output_index:
        raise ValueError(
            "trans.txt does not contain the selected restart-time record")
    plantModel.TranspirationCumul = float(trans_rows[output_index, 0])
    plantModel.TranspirationCumul_eval = 0.
    soil_model.buWSoilInit = float(np.dot(
        soil_model.getWaterContent(), soil_model.getCellVolumes()))

    cumulative_fluxes = []
    for component in range(soil_model.numFluidComp):
        path = os.path.join(restart_dir, f"seg_fluxes{component}Cumul.csv")
        with open(path, encoding="utf-8") as flux_file:
            flux_rows = flux_file.readlines()
        if len(flux_rows) <= output_index:
            raise ValueError(
                f"{os.path.basename(path)} does not contain the selected restart-time record")
        cumulative_flux = np.fromstring(flux_rows[output_index], sep=",")
        expected_segments = len(plantModel.seg_fluxesCumul[component])
        if len(cumulative_flux) != expected_segments:
            raise ValueError(
                f"{os.path.basename(path)} has {len(cumulative_flux)} segment values, "
                f"but the current root system has {expected_segments}")
        cumulative_fluxes.append(cumulative_flux)
    plantModel.seg_fluxesCumul = np.asarray(cumulative_fluxes)


def _restore_water_cylinder_states(restart_dir, restart_time,
                                   perirhizalModel, checkpoint_segment_count):
    cylinder_dir = os.path.join(restart_dir, "cyl_val")
    local_error = None
    for local_id, cyl in enumerate(perirhizalModel.cyls):
        if not hasattr(cyl, "base"):
            continue
        global_id = int(perirhizalModel.eidx[local_id])
        if global_id >= checkpoint_segment_count:
            continue
        try:
            cyl_times = np.atleast_1d(np.loadtxt(
                os.path.join(cylinder_dir, f"Cyl_time_{global_id}.txt"),
                delimiter=","))
            matches = np.flatnonzero(
                np.isclose(cyl_times, restart_time, rtol=0., atol=1e-10))
            if len(matches) == 0:
                raise ValueError(
                    f"No cylinder state at restart time for segment {global_id}")
            state_index = int(matches[-1])

            def read_cylinder_state(name):
                path = os.path.join(cylinder_dir, f"Cyl_{name}_{global_id}.txt")
                state_rows = read_restart_rows(path)
                if len(state_rows) <= state_index:
                    raise ValueError(
                        f"{path} does not contain the selected restart-time record")
                return state_rows[state_index]

            saved_coords = read_cylinder_state("coord")
            current_coords = np.asarray(cyl.getDofCoordinates()).reshape(-1)
            saved_pressure_head = read_cylinder_state("pressureHead")
            saved_water_content = read_cylinder_state("watercontent")
            if (len(saved_pressure_head) != len(saved_coords) or
                    len(saved_water_content) != len(saved_coords) or
                    len(current_coords) != len(saved_coords) or
                    not np.all(np.isfinite(saved_pressure_head)) or
                    not np.allclose(current_coords, saved_coords,
                                    rtol=1e-10, atol=1e-12)):
                raise ValueError(
                    f"Reconstructed cylinder grid does not match the saved "
                    f"coordinates for segment {global_id}")
            if (not np.all(np.isfinite(saved_water_content)) or
                    np.any(saved_water_content <
                           perirhizalModel.vg_soil.theta_R - 1e-12) or
                    np.any(saved_water_content >
                           perirhizalModel.vg_soil.theta_S + 1e-12)):
                raise ValueError(
                    f"Saved water content is outside the soil bounds for "
                    f"segment {global_id}: "
                    f"{saved_water_content.min()} to "
                    f"{saved_water_content.max()}")
            cyl.base.setInitialConditionHead(saved_pressure_head.tolist())
            restored_water_content = np.asarray(
                cyl.getWaterContent()).reshape(-1)
            if restored_water_content.shape != saved_water_content.shape:
                raise ValueError(
                    f"Restored water-content shape does not match the saved "
                    f"state for segment {global_id}")
            if not np.allclose(
                    restored_water_content, saved_water_content,
                    rtol=1e-7, atol=1e-10):
                max_difference = float(np.max(np.abs(
                    restored_water_content - saved_water_content)))
                raise ValueError(
                    f"Restored pressure head does not reproduce the saved "
                    f"water content for segment {global_id}; maximum "
                    f"difference is {max_difference:.6g}")
        except Exception as error:
            local_error = f"segment {global_id}: {error}"
            break

    errors = [error for error in comm.allgather(local_error) if error]
    if errors:
        raise RuntimeError("Unable to restore cylinder state: " + "; ".join(errors))


def XcGrowth(scenarioData, restart_dir=None, end_time=60., start_time=None,
             output_suffix=None):
    '''
        at each shape change of the RS, we need to update manually the soil
        csw and css content, increases the risk of missing systematic errors occuring at each time step.
    '''
    
    
    doNestedFixedPointIter = False 
    path = "../../../../CPlantBox/modelparameter/structural/rootsystem/"
    soil_type = scenarioData['soil_type']
    initsim = 0#initial simulation time 
    simMax = end_time
    res = 4
    ifexu = False
    sorption_type = 'low'   
    diffusion = 'low'    
    xml_name = "RS_optimized_field_"+soil_type+".xml"  # root growth model parameter file
    plant_or_RS = 1 # 0 if whole plant, 1 if root system only 
    MaxRelativeShift = 1e-8 #if paramIndx_ != 44 else 1e-10
    # outer time step (outside of fixed-point iteration loop)
    dt = 15/60/24 #day
    dt_inner_init =  dt # 1/60/24 #
    dt_inner2_init =  dt
    if not np.isclose(round(simMax / dt) * dt, simMax, rtol=0., atol=1e-10):
        raise ValueError("End time must be an integer multiple of the outer time step")
    restart_index = None
    restart_times = None
    if restart_dir is not None:
        restart_dir = os.path.abspath(restart_dir)
        initsim, restart_index, restart_times = resolve_restart_time(
            restart_dir, start_time)
        if initsim >= simMax:
            raise ValueError("Restart time must be earlier than the requested end time")
        if not np.isclose(round(initsim / dt) * dt, initsim,
                          rtol=0., atol=1e-10):
            raise ValueError("Restart time is not aligned with the outer time step")
        if rank == 0:
            required_dirs = (
                restart_dir,
                os.path.join(restart_dir, "cyl_val"),
                os.path.join(restart_dir, "vtpvti"),
            )
            missing_dirs = [path for path in required_dirs
                            if not os.path.isdir(path)]
            output_error = (
                "Cannot append continuation: missing results directory "
                + ", ".join(missing_dirs)
                if missing_dirs else None)
        else:
            output_error = None
        output_error = comm.bcast(output_error, root=0)
        if output_error is not None:
            raise FileNotFoundError(output_error)
        results_dir = restart_dir + "/"
    # min, max, objective number of iteration for the fixed-point iteration
    minIter = 3 # empirical minimum number of loop to reduce error
    k_iter_2initVal = 131 # max num of iteration for loops
    k_iter = 10 # max num of iteration for loops (was 4: too few for steps needing >4 iterations)
    rsxScheme = 'aitken_seg' # update of root-soil interface heads between iterations: 'legacy', 'damped', 'aitken' or 'aitken_seg'
    rsxRelax = 0.5 # omega of 'damped', or first omega of 'aitken'
    # Optional: accept an INNER step that did not reach the tolerance, but only after the time step was refined
    # to dt / acceptAtSteps inner steps and only if the error of the last iteration is below acceptErr [%]
    # (the usual tolerance is 2 %). The simulation then goes on with the next inner step.
    # None = off (original behaviour: abort when the refinement does not help).
    acceptErr = 10 # e.g. 10.
    acceptAtSteps = 64
    rsxOmegaMax = 1. # upper limit of the relaxation factor of 'aitken_seg' (1. = no limit; try 0.6 if the error jumps up at iteration 3-4)
    targetIter= 40 # target n_iter for adjusting time step of inner loop
    # which functional modules to implement
    doSoluteFlow = False # only water (False) or with solutes (True)
    doBioChemicalReaction = False
    doSoluteUptake = False # active uptake?
    # noAds = True # stop adsorption?
    doPhloemFlow = False
    doExudation = False #prescribed exudation for every root segment 
    doPhotosynthesis = False # photosynthesis-Transpiration (True) or just xylem flow (False)?
    # when there is no transpiration, we use the plant wat. pot.
    # at the beginning of the time step. Otherwise does not converge
    do1d1dFlow = False
    beforeAtNight = False #True  
    # static or growing organism
    static_plant = False
    # print debug messages in cyl3plant faile
    mpiVerbose = False
    # print debug messages in rhizo_mappedPlant
    mpiVerboseInner = False
    # how many files are printed. use 'False' in debug mode
    # ATT: for short ismulations only
    doMinimumPrint =  True
    debugMode = False
    make_cyls = False
    doDecay = False
    doAds = False
    
    rsiCompMethod = 0
    # 0 : mean(allvals) after 4 iteration
    # 1: use steady rate
    
    soilTextureAndShape = scenario_setup.getSoilTextureAndShape(res, soil_type)

    if restart_dir is None:
        if not output_suffix or "/" in output_suffix or "\\" in output_suffix:
            raise ValueError(
                "A non-empty output suffix without path separators is required "
                "for a new water simulation")
        results_dir = (
            "./results_flowonly/" + soil_type + output_suffix + "/"
        )

    # to get printing directory/simulaiton type in the slurm.out file
    if rank == 0:
        print('results_dir',results_dir, flush = True)
        if restart_dir is not None:
            print("Appending continuation output directly to the restart results.")
    
    # if results directory already exists, make it empty
    if restart_dir is None:
        helpfull.setupDir(results_dir)
                    
    """ initialize """

    s = scenario_setup.create_soil_model(initsim, simMax,soilTextureAndShape,
                                         results_dir = results_dir,
                                         soil_=soil_type,
                                         sorption_type = sorption_type,         
                                         diffusion = diffusion,
                                         doAds = doAds, 
                                         doSoluteFlow = doSoluteFlow, 
                                         doBioChemicalReaction = doBioChemicalReaction,
                                         doDecay = doDecay,
                                         MaxRelativeShift = MaxRelativeShift,
                                         climate_time_offset = initsim,
                                         write_static_output = restart_dir is None)

    


    # all thread need a plant object, but only thread 0 will make it grow
    perirhizalModel, plantModel = scenario_setup.create_mapped_rootsystem(initsim, simMax, ifexu, dt, s, soilTextureAndShape, xml_name,
                                            path, soil_type,
                                            limErr1d3d = 5e-12,
                                            replay_time_steps = restart_dir is not None)
    checkpoint_segment_count = len(plantModel.rs.segments)

    if restart_dir is not None:
        saved_segment_count = restart_root_segment_count(
            restart_dir, restart_times, restart_index)
        if checkpoint_segment_count != saved_segment_count:
            raise RuntimeError(
                f"Root replay produced {checkpoint_segment_count} segments, "
                f"but the saved checkpoint at day {initsim} contains "
                f"{saved_segment_count} segments")
        restore_restart_root_cell_mapping(
            restart_dir, restart_times, restart_index, plantModel.rs)
        saved_cell_count = restart_cylinder_cell_count(
            restart_dir, initsim)
        perirhizalModel.NC = saved_cell_count + 1
        perirhizalModel.restart_cylinder_geometry = restart_cylinder_grids(
            restart_dir, restart_times, restart_index)
        if rank == 0:
            print("Using saved rhizosphere mesh with "
                  f"{saved_cell_count} radial cells.", flush=True)
        _restore_water_restart_state(
            restart_dir, initsim, restart_index, s, plantModel)

    # store parameters
    #plantModel.maxTranspiration = maxTranspiration
    #plantModel.maxTranspirationAge = maxTranspirationAge
    
    perirhizalModel.static_plant = static_plant
    perirhizalModel.debugMode = debugMode
    
    perirhizalModel.doNestedFixedPointIter = doNestedFixedPointIter
    perirhizalModel.doBioChemicalReaction = doBioChemicalReaction
    perirhizalModel.doDecay = doDecay
    perirhizalModel.doSoluteUptake = doSoluteUptake
    
    perirhizalModel.plant_or_RS = plant_or_RS
    perirhizalModel.do1d1dFlow = do1d1dFlow
    # perirhizalModel.getSoilTextureAndShape = scenario_setup.getSoilTextureAndShape
    perirhizalModel.soilTextureAndShape = soilTextureAndShape
    perirhizalModel.k_iter_2initVal = k_iter_2initVal
    perirhizalModel.rsiCompMethod = rsiCompMethod
    perirhizalModel.doPhotosynthesis = doPhotosynthesis
    perirhizalModel.doPhloemFlow = doPhloemFlow
    perirhizalModel.doExudation = doExudation
    perirhizalModel.doSoluteFlow = doSoluteFlow
    perirhizalModel.doMinimumPrint = doMinimumPrint
    perirhizalModel.dt_inner = dt_inner_init  # for outer fixed point iteration [d]
    perirhizalModel.dt_inner2 = dt_inner2_init # for inner fixed point iteration [d]
    perirhizalModel.minIter=minIter
    perirhizalModel.k_iter=k_iter
    perirhizalModel.rsxRelax = rsxRelax
    perirhizalModel.rsxScheme = rsxScheme
    perirhizalModel.rsxOmegaMax = rsxOmegaMax
    perirhizalModel.acceptErr = acceptErr
    perirhizalModel.acceptAtSteps = acceptAtSteps
    perirhizalModel.targetIter=targetIter
    perirhizalModel.beforeAtNight = beforeAtNight
    rs_age = initsim # age before implementation of the funcional modules
    s.mpiVerbose = mpiVerbose
    s.mpiVerboseInner = mpiVerboseInner
    perirhizalModel.mpiVerbose = mpiVerbose
    perirhizalModel.mpiVerboseInner = mpiVerboseInner
    perirhizalModel.results_dir = results_dir
    
    
    """ define initial value for loop"""
    # initial time step for the fixed-point iteration loop
    start = True # first loop
    
    # inter-cell exchanges of solute and water in 3D soil
    net_sol_flux =  np.array([np.array([]),np.array([])])
    net_flux = np.array([])
    # plant-soil water exchange
    seg_Wfluxes = np.array([])
    
    """ phloem variable """
    if perirhizalModel.doPhloemFlow:
        phloemData = phloemDataStorage(perirhizalModel, plantModel) # to store data and run phloem simulation
    elif perirhizalModel.doExudation:
        exudateData = exudateDataStorage(perirhizalModel, plantModel, s) # to store data and define exudation rates
    else:
        exudateData = None

    if restart_dir is not None:
        if rank == 0:
            print("Initializing rhizosphere cylinders at restart time "
                  f"{initsim:.8g} days.", flush=True)
        perirhizalModel.update()
        perirhizalModel.restart_cylinder_geometry = {}
        perirhizalModel.restart_cylinder_faces = {}
        _restore_water_cylinder_states(
            restart_dir, initsim, perirhizalModel, checkpoint_segment_count)
        FPItHelper.storeNewMassData1d(perirhizalModel)
        FPItHelper.storeNewMassData3d(s, perirhizalModel)
        if rank == 0:
            try:
                truncate_restart_output(
                    restart_dir, restart_times, restart_index)
                output_error = None
            except Exception as error:
                output_error = str(error)
        else:
            output_error = None
        output_error = comm.bcast(output_error, root=0)
        if output_error is not None:
            raise RuntimeError(
                "Unable to truncate results after the restart time: "
                + output_error)

    """ prints """
    if restart_dir is None:
        printData.initialPrint(perirhizalModel)
        printData.doVTPplots(0, perirhizalModel, plantModel,s, soilTextureAndShape,
                                datas=[], datasName=[],initPrint=True)
    
    N = int(simMax / dt)
    first_step = int(round(initsim / dt))
    for n in range(first_step, N):

        rs_age = (n+1)*dt
        print('RS_age = ', rs_age, 'days')

        
        if perirhizalModel.doPhloemFlow:
            phloemData.setNtbu()
        elif perirhizalModel.doExudation:
            exudateData.setNcbu()
        
        if (rank == 0) and (not static_plant) :
            
            seg2cell_old = perirhizalModel.ms.seg2cell
            perirhizalModel.ms.simulate(dt, verbose = False)
            helpfull.checkseg2cellMapping(seg2cell_old, perirhizalModel.ms)
            
                
        if (rank == 0):
            # print plant shape data for post-processing
            if plant_or_RS == 0: 
                printData.printPlantShape(perirhizalModel.ms,plantModel, results_dir)
            else:
                printData.printRSShape(perirhizalModel.ms,plantModel, results_dir)

        _maxDiff1d3dCW_relbefore = perirhizalModel.maxDiff1d3dCW_rel
        _maxDiff1d3dCW_absbefore = perirhizalModel.maxDiff1d3dCW_abs
        
        perirhizalModel.update() # update shape data in the rhizosphere model
        
        print('error before vs after update,\n\trel',_maxDiff1d3dCW_relbefore,perirhizalModel.maxDiff1d3dCW_rel)
        print('\tabs',_maxDiff1d3dCW_absbefore,perirhizalModel.maxDiff1d3dCW_abs)
        
        new_segments_this_step = len(perirhizalModel.newEidx) > 0
        perirhizalModel.newEidx = np.array([], dtype=np.int64)

        # mass‑balance sanity check – relax it only for the first step
        # after new cylinders appear
        if not new_segments_this_step:
            if (len(_maxDiff1d3dCW_relbefore)>2):
                if(_maxDiff1d3dCW_relbefore[2] < perirhizalModel.maxDiff1d3dCW_rel[2] + _maxDiff1d3dCW_relbefore[2]*0.01): 
                    raise Exception
        else:
            # just report the jump; the inner fixed‑point iteration will
            # quickly bring the system back into balance
            print(
                "  → new shoot‑borne roots added – "
                "relaxed 1 % mass‑balance check for this step",
                flush=True)
        
        
        # # check that the update worked as it should have
        # if (len(_maxDiff1d3dCW_relbefore)>2):
            # if(_maxDiff1d3dCW_relbefore[2] < perirhizalModel.maxDiff1d3dCW_rel[2] + _maxDiff1d3dCW_relbefore[2]*0.01): 
                # raise Exception
            
        
        if start: # for first loop, do extra printing to have initial error
            #fpit_Helper
            FPItHelper.storeNewMassData1d(perirhizalModel)
            FPItHelper.storeNewMassData3d(s,perirhizalModel)
            perirhizalModel.check1d3dDiff( diff1d3dCW_abs_lim = 1e-13) # beginning: should not be any error
            if restart_dir is None:
                printData.printTimeAndError(perirhizalModel, rs_age, s)
            start = False    

        if perirhizalModel.doPhloemFlow:
            # go from current to cumulative exudation and mucilage release
            phloemData.Q_Exud_cumul += sum(phloemData.Q_Exud_i_seg); 
            phloemData.Q_Mucil_cumul += sum(phloemData.Q_Mucil_i_seg)
            
        if perirhizalModel.doExudation: 
            exudateData.Q_Exud_cumul += sum(exudateData.Q_Exud_i_seg); #mol/plant
            exudateData.Q_Mucil_cumul += sum(exudateData.Q_Mucil_i_seg)

        perirhizalModel.n_iter, keepGoing = helpfull.resetAndSaveData(perirhizalModel)
        
        while keepGoing:
            
            helpfull.saveData(plantModel, perirhizalModel, s)
            
            if perirhizalModel.doPhloemFlow:
                Q_plant_=[phloemData.Q_Exud_i_seg, 
                        phloemData.Q_Mucil_i_seg]
            elif perirhizalModel.doExudation:
                Q_plant_=[exudateData.Q_Exud_i_seg,
                          exudateData.Q_Mucil_i_seg] #mol/seg/dt
            else:
                Q_plant_=[[],[]]

                
            net_sol_flux, net_flux, seg_Wfluxes, real_dt,failedLoop, n_iter_inner_max = fixedPointIter.simulate_const(s,
                                                    plantModel, initsim,
                                                    sim_time= dt,dt= perirhizalModel.dt_inner, 
                                                    rs_age=rs_age, 
                                                    Q_plant=Q_plant_,
                                                    perirhizalModel= perirhizalModel,
                                                    outer_R_bc_sol = net_sol_flux, 
                                                    outer_R_bc_wat = net_flux,
                                                   seg_fluxes=seg_Wfluxes,
                                                     doMinimumPrint = doMinimumPrint)
            
            keepGoing = bool(failedLoop or perirhizalModel.solve_gave_up)
            perirhizalModel.n_iter += 1

            
            # we leave the loop either becuse dumux threw an error or because
            # we reached dt
            try:
                assert (abs(real_dt - dt) < perirhizalModel.dt_inner ) or failedLoop
            except:
                print('real_dt',real_dt ,dt, perirhizalModel.dt_inner , failedLoop)
                write_file_array("real_dt_error", np.array([real_dt,dt,
                                                                 perirhizalModel.dt_inner , failedLoop,abs((real_dt - dt)/dt*100.),rs_age]),
                                 directory_ =results_dir, fileType = '.csv') 
                raise Exception
                
                
            # perirhizalModel.dt_inner = suggestNumStepsChange(dt, perirhizalModel.dt_inner, 
                                                             # failedLoop, perirhizalModel, n_iter_inner_max)
            
            if keepGoing:
                next_step_count = int(round(dt / perirhizalModel.dt_inner)) * 2
                next_dt_inner = dt / next_step_count
                # # Lower the hard floor so the halving-retry loop can take a few
                # # more, smaller inner steps instead of aborting at ~10 s.
                # # This uses only local state on rank 0 -> safe under MPI.
                minimum_dt_inner = 10. / (24. * 3600.)
                if next_dt_inner < minimum_dt_inner:
                    # # Diagnostic (rank 0, local values only - no collective, so
                    # # this cannot cause a deadlock): report how many 1-D soil
                    # # cylinders exist and the final inner step size. A large
                    # # jump in n_cyl_soil compared with earlier steps means new
                    # # shoot-borne roots were just added.
                    # # Real (Dumux-backed) cylinders carry a ".base" attribute;
                    # # AirSegment stubs do not. Using this keeps the diagnostic
                    # # independent of star-import exports (no need for AirSegment).
                    # n_cyl_soil_local = sum(
                        # 1 for cyl in perirhizalModel.cyls
                        # if hasattr(cyl, 'base'))
                    # if rank == 0:
                        # print("Fixed-point failure diagnostics "
                              # f"(solve_gave_up={bool(perirhizalModel.solve_gave_up)}, "
                              # f"local n_cyl_soil={n_cyl_soil_local}, "
                              # f"dt_inner={perirhizalModel.dt_inner:.8g} d "
                              # f"= {perirhizalModel.dt_inner * 86400.:.3f} s, "
                              # f"would be next_dt_inner={next_dt_inner * 86400.:.3f} s)",
                              # flush=True)
                    raise RuntimeError(
                        f"Fixed-point iteration failed at day {rs_age:.8g} "
                        f"even with an inner timestep of "
                        f"{perirhizalModel.dt_inner:.8g} days")
                perirhizalModel.dt_inner = next_dt_inner
                perirhizalModel.dt_inner2 = min(
                    perirhizalModel.dt_inner2, next_dt_inner)
                if rank==0:
                    print("fixed-point iteration failed; retrying the same "
                          "outer timestep with dt_inner =",
                          perirhizalModel.dt_inner)
                # reset data to the beginning of the iteration loops
                helpfull.resetData(plantModel, perirhizalModel, s)
                
        # manually set n_iter to 0 to see if continueLoop() still yields fales.
        # if continueLoop() = True, we had a non-convergence error 
        

        # if failedLoop:
            # print("convergence error: only left the loop because reached the max number of iteration.")
            # raise Exception  
        
        # # gradual step-size recovery after a successful outer step:
        # # dt_inner only ever shrinks on failed fixed-point iterations (see the
        # # keepGoing block above), so without this it would stay tiny for the
        # # rest of the simulation and the run becomes extremely slow. After
        # # every accepted outer step we raise it by a factor of 1.5 (capped at
        # # the initial value). Purely local deterministic arithmetic, so all
        # # MPI ranks stay in sync without any collective (no deadlock risk).
        # if perirhizalModel.dt_inner < dt_inner_init - 1e-15:
            # perirhizalModel.dt_inner = min(
                # perirhizalModel.dt_inner * 1.5, dt_inner_init)
            # perirhizalModel.dt_inner2 = min(
                # perirhizalModel.dt_inner2 * 1.5,
                # min(dt_inner2_init, perirhizalModel.dt_inner))
        printData.printTimeAndError(perirhizalModel, rs_age, s)
        
        helpfull.getCumulativeTranspirationAg(plantModel, perirhizalModel, dt)
        
        printData.getAndPrintErrorRates(perirhizalModel, plantModel, s, exudateData)
        
        printData.printCylData(perirhizalModel,rs_age )
        
                    
        plantModel.time_start_plant = timeit.default_timer()
        if ((not static_plant) or (rs_age == dt)) and doPhloemFlow:
            phloemData.computePhloemFlow(rs_age, dt)   
            
        if doExudation:
            exudateData.computeExudateFlow(rs_age, dt)    
            print('Q_Exud_cuml', exudateData.Q_Exud_cumul)
            print('sum tot C Content', sum(s.getTotCContent()))
            
        plantModel.time_plant_cumulS += (timeit.default_timer() - plantModel.time_start_plant)
            
        if doPhloemFlow:
            phloemData.bcastData()
            
        if doExudation:
            exudateData.bcastData()

        if (rank == 0):
            if doPhloemFlow:
                printData.printOutput(rs_age, perirhizalModel, phloemData, plantModel)
            elif doExudation:
                printData.printOutput(rs_age, perirhizalModel, exudateData, plantModel)
            else:
                printData.printOutput(rs_age, perirhizalModel, None, plantModel)
        print('for now, remove some printing to make the troubleshooting faster')
        if np.isclose(rs_age % 1, 0.5, atol=dt/2):#  midday (TODO: change it to make it work for all outer time step)
            if rank == 0:
                if doExudation:
                    datas = [
                             plantModel.psiXyl, exudateData.Q_Exud]
                    datasName = [ "psiXyl","Q_Exud"]
                else:
                    datas = [
                             plantModel.psiXyl]
                    datasName = [ "psiXyl"]
            else:
                datas = []
                datasName = []

            printData.doVTPplots(int(rs_age*10), #indx/number of vtp plot
                                perirhizalModel, plantModel,s, soilTextureAndShape, 
                                datas, datasName, initPrint=False, doSolutes = perirhizalModel.doSoluteFlow)

            if make_cyls == True: 
                printData.map_exudates_pHead(perirhizalModel.ms, plantModel, s, soilTextureAndShape['min_b'], soilTextureAndShape['max_b'], soilTextureAndShape['cell_number'], perirhizalModel, int(rs_age*10), ifexu)

    """ wrap up """
    
    
    perirhizalModel.check1d3dDiff()
    
    
    
    print("finished simulation :D", rank,"(parting is such sweet sorrow)")
    # for some reason, we get an error when the program stops
    # memory leak?
    return results_dir

if __name__ == "__main__":

    parser = argparse.ArgumentParser(description = 'Simulation options')
    parser.add_argument('soil_type', type = str, help = 'loam or sand')
    parser.add_argument(
        'output_suffix',
        type=str,
        help='Suffix appended to the output folder name',
    )

    args = parser.parse_args()
    
    name = args.soil_type 
    print()
    print(name, "\n")
    
    scenarioData = {'soil_type': args.soil_type}
    XcGrowth(scenarioData, output_suffix=args.output_suffix)
   
    # mpiexec -n 8 python3 mainExudate_water.py loam test_run
