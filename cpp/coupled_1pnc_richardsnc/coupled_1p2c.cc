// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:

/*!
 * Couples the root system stomata model (based on 1pnc),
 * to the richards equation (in soil) with a monolythic coupling
 */
#include <config.h>

#include <ctime>
#include <iostream>

// Dune
#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/timer.hh>
#include <dune/grid/io/file/dgfparser/dgfexception.hh>
#include <dune/grid/io/file/vtk.hh>
#include <dune/istl/io.hh>
#include <dune/grid/common/rangegenerators.hh>

// Dumux
#include <dumux/common/parameters.hh>
// #include <dumux/common/valgrind.hh>
#include <dumux/common/dumuxmessage.hh>
#include <dumux/common/defaultusagemessage.hh>
#include <dumux/linear/seqsolverbackend.hh> 
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/linearalgebratraits.hh> 
#include <dumux/nonlinear/newtonsolver.hh>
#include <dumux/common/timeloop.hh>
#include <dumux/assembly/fvassembler.hh>
#include <dumux/io/vtkoutputmodule.hh>
#include <dumux/io/grid/gridmanager.hh>

// #include <dumux/periodic/tpfa/periodicnetworkgridmanager.hh>
#include <dumux/periodic/tpfa/fvgridgeometry.hh>

#include <dumux/multidomain/traits.hh>
#include <dumux/multidomain/fvassembler.hh>
#include <dumux/multidomain/newtonsolver.hh>

// growth model
#include <Plant.h>

// dumux-rosi
#include <dumux/growth/rootsystemgridfactory.hh>
#include <dumux/growth/growthinterface.hh>
#include <dumux/growth/cplantboxadapter.hh>
#include <dumux/growth/gridgrowth.hh>

#include "../roots_1pnc/rootsproblem_1p2c.hh" // Stomata model
#include "../soil_richardsnc/richards1p2cproblem.hh" // Richards model in soil

#include "propertiesCC.hh" // includes root properties, soil properties, redefines coupling manager

namespace Dumux {

using SoilTypeTag = Properties::TTag::Richards2CCC;
using RootTypeTag = Properties::TTag::RootsOnePTwoCCCTpfa;



/**
 * debugging
 */
using SoilFVGridGeometry = GetPropType<SoilTypeTag, Properties::GridGeometry>;
template<class SoilGridVariables, class SoilSolution>
void soilControl(const SoilFVGridGeometry& gridGeometry, const SoilGridVariables& gridVariables,
    const SoilSolution& sol, const SoilSolution& oldSol, double t, double dt) {
    double cVol = 0.;
    double oldVol = 0.;
    const auto& gridView = gridGeometry.gridView();  // soil
    for (const auto& element : elements(gridView)) { // soil elements
        auto fvGeometry = localView(gridGeometry); // soil solution -> volume variable
        fvGeometry.bindElement(element);
        auto elemVolVars = localView(gridVariables.curGridVolVars());
        elemVolVars.bindElement(element, fvGeometry, sol);
        for (const auto& scv : scvs(fvGeometry)) {
            cVol += elemVolVars[scv].saturation(0)*scv.volume();
        }
        elemVolVars.bindElement(element, fvGeometry, oldSol);
        for (const auto& scv : scvs(fvGeometry)) {
            oldVol += elemVolVars[scv].saturation(0)*scv.volume();
        }
    }
    std::cout << "\nWater in domain: " << cVol*1.e6 << " g at day " << t/24/3600 << " \n";
    std::cout << "...   a change of: " << (oldVol-cVol)*1.e3 << " kg = " << (oldVol-cVol)*1.e6*24*3600/dt << " g/day \n" ;
}
} // namespace Dumux



/**
 * and so it begins...
 */
int main(int argc, char** argv) try
{
    using namespace Dumux;

    // initialize MPI, finalize is done automatically on exit
    const auto& mpiHelper = Dune::MPIHelper::instance(argc, argv); // of type MPIHelper, or FakeMPIHelper (in mpihelper.hh)
    if (mpiHelper.rank() == 0) { // print dumux start message
        DumuxMessage::print(/*firstCall=*/true);
    } else {
        throw Dumux::ParameterException("Care! Foamgrid does not support parallel computation");
    }

    // parse command line arguments and input fileProperties
    Parameters::init(argc, argv);
    std::string rootName = getParam<std::string>("Problem.RootName");
    Parameters::init(0, argv, rootName);
    std::string soilName = getParam<std::string>("Problem.SoilName");
    Parameters::init(0, argv, soilName);
    Parameters::init(argc, argv);

    // Define the sub problem type tags (see properties.hh)
    int simtype = Properties::simtype;

    // soil grid
    GridManager<GetPropType<SoilTypeTag, Properties::Grid>> soilGridManager;
    soilGridManager.init("Soil"); // pass parameter group (see input file)

    // soil grid geometry
    const auto& soilGridView = soilGridManager.grid().leafGridView();
    using SoilFVGridGeometry = GetPropType<SoilTypeTag, Properties::GridGeometry>;
    auto soilGridGeometry = std::make_shared<SoilFVGridGeometry>(soilGridView);
    soilGridGeometry->update(soilGridView);

    // root gridmanager and grid
    using GlobalPosition = Dune::FieldVector<double, 3>;
    using Grid = Dune::FoamGrid<1, 3>;
    std::shared_ptr<Grid> rootGrid;
    GridManager<Grid> rootGridManager; // only for dgf
    std::shared_ptr<CPlantBox::Plant> rootSystem; // only for rootbox
    std::shared_ptr<CPlantBox::SDF_PlantBox> soilBox; // only for rootbox: confining geometry = soil domain [cm]
    GrowthModule::GrowthInterface<GlobalPosition>* growth = nullptr; // in case of RootBox (or in future PlantBox)
	double initialTime = getParam<double>("RootSystem.Grid.InitialT", 1.);
	int seed = getParam<int>("RootSystem.Seed", -1); 	
    if (simtype==Properties::dgf) { // for a static dgf grid
        std::cout << "\nSimulation type is dgf \n\n" << std::flush;
        rootGridManager.init("RootSystem");
        rootGrid = std::shared_ptr<Grid>(&rootGridManager.grid(), Properties::empty_delete<Grid>());
    } else if (simtype==Properties::rootbox) { // for a root model (static or dynamic)
        std::cout << "\nSimulation type is RootBox \n\n" << std::flush;
        rootSystem = std::make_shared<CPlantBox::Plant>();
        rootSystem->readParameters(getParam<std::string>("RootSystem.Grid.File"));//, "modelparameter/");
        // make sure we don't grow above the soil, but allow to grow in x and y because we will do the periodic mapping TODO
        // rootSystem->setGeometry(new CPlantBox::SDF_HalfPlane(CPlantBox::Vector3d(0.,0.,0.5), CPlantBox::Vector3d(0.,0.,1.))); // care, collar needs to be top, make sure plant seed is located below -1 cm
        const auto size = soilGridGeometry->bBoxMax() - soilGridGeometry->bBoxMin();
        soilBox = std::make_shared<CPlantBox::SDF_PlantBox>(size[0]*100, size[1]*100, size[2]*100);
        rootSystem->setGeometry(soilBox);
        if (seed >= 0) {
            rootSystem->setSeed(seed); // fixed random seed -> same plant in each run (initialize() takes a verbose flag, not a seed)
        }
        rootSystem->initialize();
		rootSystem->simulate(initialTime, true);//need to have the plant grow befor creating the grid
        double shootZ = getParam<double>("RootSystem.Grid.ShootZ", 0.); // root system initial time
        rootGrid = GrowthModule::RootSystemGridFactory::makeGrid(*rootSystem, shootZ, true); // in dumux/growth/rootsystemgridfactory.hh
        //  todo static soil for hydrotropsim ...
        //    auto soilLookup = SoilLookUpBBoxTree<GrowthModule::Grid> (soilGridView, soilGridGeoemtry->boundingBoxTree(), saturation);
        //    rootSystem->setSoil(&soilLookup);
        growth = new GrowthModule::CPlantBoxAdapter<GlobalPosition>(rootSystem);
    }

    // checks that all root nodes are inside the soil domain (CPlantBox confines the roots only softly)
    auto checkConfinement = [&](double t) {
        if (!soilBox) { return; } // dgf grid, no confining geometry
        const auto nodes = rootSystem->getNodes(); // [cm]
        int c = 0;
        double maxDist = 0.; // [cm]
        for (const auto& n : nodes) {
            double d = soilBox->getDist(n); // < 0 inside, > 0 outside [cm]
            if (d > 0.) {
                c++;
                maxDist = std::max(maxDist, d);
            }
        }
        std::cout << "checkConfinement() at t = " << t/86400. << " d: " << c << " of " << nodes.size()
                  << " root nodes outside the soil domain\n" << std::flush;
        if (c > 0) {
            DUNE_THROW(Dune::InvalidStateException, "checkConfinement(): " << c << " of " << nodes.size()
                       << " root nodes are outside the soil domain, furthest " << maxDist << " cm outside (t = " << t/86400. << " d)");
        }
    };
    checkConfinement(0.); // initial root system

    // root grid geometry
    const auto& rootGridView = rootGrid->leafGridView();
    using FVGridGeometry = GetPropType<RootTypeTag, Properties::GridGeometry>;
    auto rootGridGeometry = std::make_shared<FVGridGeometry>(rootGridView);
    rootGridGeometry->update(rootGridView);

    ////////////////////////////////////////////////////////////
    // run stationary or dynamic problem on this grid
    ////////////////////////////////////////////////////////////

    // the mixed dimension type traits
    using Traits = MultiDomainTraits<SoilTypeTag, RootTypeTag>;
    constexpr auto soilDomainIdx = Traits::template SubDomain<0>::Index();
    constexpr auto rootDomainIdx = Traits::template SubDomain<1>::Index();

    // the coupling manager
    using CouplingManager = GetPropType<SoilTypeTag, Properties::CouplingManager>;
    auto couplingManager = std::make_shared<CouplingManager>(soilGridGeometry, rootGridGeometry);

    // the problems
    using SoilProblem = GetPropType<SoilTypeTag, Properties::Problem>;
    auto soilProblem = std::make_shared<SoilProblem>(soilGridGeometry);
    soilProblem->setCouplingManager(&(*couplingManager));
    using RootProblem = GetPropType<RootTypeTag, Properties::Problem>;
    auto rootProblem = std::make_shared<RootProblem>(rootGridGeometry);
    rootProblem->setCouplingManager(&(*couplingManager));

    // the solution vector
    Traits::SolutionVector sol;
    sol[soilDomainIdx].resize(soilGridGeometry->numDofs());
    sol[rootDomainIdx].resize(rootGridGeometry->numDofs());
    soilProblem->applyInitialSolution(sol[soilDomainIdx]);
    rootProblem->applyInitialSolution(sol[rootDomainIdx]);
    auto oldSol = sol;

    // initial root growth
    GrowthModule::GridGrowth<RootTypeTag>* gridGrowth = nullptr;
    if (simtype==Properties::rootbox) {
        gridGrowth = new GrowthModule::GridGrowth<RootTypeTag>(rootGrid, rootGridGeometry, growth, sol[rootDomainIdx]); // in growth/gridgrowth.hh
        // std::cout << "...grid grower initialized \n" << std::flush;
        // initialTime = getParam<double>("RootSystem.Grid.InitialT")*24*3600;
        // gridGrowth->grow(initialTime);
        // std::cout << "\ninitial growth performed... \n" << std::flush;
    }

    // obtain parameters from the cplantbox or dgf
    if (simtype==Properties::dgf) {
        rootProblem->spatialParams().initParameters(*rootGridManager.getGridData());
    } else if (simtype==Properties::rootbox){
        rootProblem->spatialParams().updateParameters(*growth);
    }

    // the solution vector
    sol[soilDomainIdx].resize(soilGridGeometry->numDofs());
    sol[rootDomainIdx].resize(rootGridGeometry->numDofs());
    soilProblem->applyInitialSolution(sol[soilDomainIdx]);
    rootProblem->applyInitialSolution(sol[rootDomainIdx]);
    oldSol = sol;


    // coupling manager
    couplingManager->init(soilProblem, rootProblem, sol);
    soilProblem->computePointSourceMap();
    rootProblem->computePointSourceMap();

    // the grid variables
    using SoilGridVariables = GetPropType<SoilTypeTag, Properties::GridVariables>;
    auto soilGridVariables = std::make_shared<SoilGridVariables>(soilProblem, soilGridGeometry);
    soilGridVariables->init(sol[soilDomainIdx]);
    using RootGridVariables = GetPropType<RootTypeTag, Properties::GridVariables>;
    auto rootGridVariables = std::make_shared<RootGridVariables>(rootProblem, rootGridGeometry);
    rootGridVariables->init(sol[rootDomainIdx]);

    // update the saturation vector
    // RootSoil::updateSaturation(saturation, *soilGridGeoemtry, *soilGridVariables, sol[soilDomainIdx]);

    // get some time loop parameters & instantiate time loop
    bool grow = false;
    const auto tEnd = getParam<double>("TimeLoop.TEnd");
    std::shared_ptr<CheckPointTimeLoop<double>> timeLoop;
    if (tEnd > 0) { // dynamic problem
        grow = getParam<bool>("RootSystem.Grid.Grow", false); // use grid growth
        auto initialDt = getParam<double>("TimeLoop.DtInitial"); // initial time step
        timeLoop = std::make_shared<CheckPointTimeLoop<double>>(/*start time*/0., initialDt, tEnd);
        timeLoop->setMaxTimeStepSize(getParam<double>("TimeLoop.MaxTimeStepSize"));
        if (hasParam("TimeLoop.CheckTimes")) {
            std::vector<double> checkPoints = getParam<std::vector<double>>("TimeLoop.CheckTimes");
            std::cout << "using "<< checkPoints.size() << "check times \n";
            for (auto p : checkPoints) {
                timeLoop->setCheckPoint(p);
            }
        }
        if (hasParam("TimeLoop.PeriodicCheckTimes")) {
            std::cout << "using periodic check times \n";
            timeLoop->setPeriodicCheckPoint(getParam<double>("TimeLoop.PeriodicCheckTimes"));
        }
    } else { // static
    }

    // intialize the vtk output module
    using SoilSolution = std::decay_t<decltype(sol[soilDomainIdx])>;
    VtkOutputModule<SoilGridVariables, SoilSolution> soilVtkWriter(*soilGridVariables, sol[soilDomainIdx], soilProblem->name());
    GetPropType<SoilTypeTag, Properties::IOFields>::initOutputModule(soilVtkWriter);
    soilVtkWriter.write(0.0);

    using RootSolution = std::decay_t<decltype(sol[rootDomainIdx])>;
    VtkOutputModule<RootGridVariables, RootSolution> rootVtkWriter(*rootGridVariables, sol[rootDomainIdx], rootProblem->name());
    GetPropType<RootTypeTag, Properties::IOFields>::initOutputModule(rootVtkWriter);

    rootProblem->userData("pSoil", sol[rootDomainIdx]);
    rootProblem->userData("pXylem", sol[rootDomainIdx]); // xylem pressure head [cm]
    rootProblem->userData("radius", sol[rootDomainIdx]);
    rootProblem->userData("order", sol[rootDomainIdx]);
    rootProblem->userData("id", sol[rootDomainIdx]);
    rootProblem->userData("axialFlux", sol[rootDomainIdx]); // todo wrong (coarse approximation)
    rootProblem->userData("radialFlux", sol[rootDomainIdx]);
    rootProblem->userData("age", sol[rootDomainIdx]);
    rootProblem->userData("initialPressure",sol[rootDomainIdx]);
    rootProblem->userData("kr", sol[rootDomainIdx]);
    rootProblem->userData("kx", sol[rootDomainIdx]);
    rootVtkWriter.addField(rootProblem->p(), "p [cm]");
    rootVtkWriter.addField(rootProblem->pXylem(), "p xylem [cm]");
    rootVtkWriter.addField(rootProblem->radius(), "radius [m]"); // not in cm, because of tube plot
    rootVtkWriter.addField(rootProblem->order(), "order [1]");
    rootVtkWriter.addField(rootProblem->id(), "id [1]");
    rootVtkWriter.addField(rootProblem->axialFlux(), "axial flux [cm3/d]");
    rootVtkWriter.addField(rootProblem->radialFlux(), "radial flux [cm3/d]");
    rootVtkWriter.addField(rootProblem->age(), "age [d]");
    rootVtkWriter.addField(rootProblem->initialPressure(), "initial pressure [cm]");
    rootVtkWriter.addField(rootProblem->kr(), "kr [cm/hPa/d]");
    rootVtkWriter.addField(rootProblem->kx(), "kx [cm4/hPa/day]");
    rootProblem->updateSoilPressure(); // soil pressure head around the segments [cm]
    rootVtkWriter.write(0.0);

    // the assembler with time loop for instationary problem
    using Assembler = MultiDomainFVAssembler<Traits, CouplingManager, DiffMethod::numeric>;
    std::shared_ptr<Assembler> assembler;
    if (tEnd > 0) {
        assembler = std::make_shared<Assembler>(std::make_tuple(soilProblem, rootProblem),
            std::make_tuple(soilGridGeometry, rootGridGeometry),
            std::make_tuple(soilGridVariables, rootGridVariables),
            couplingManager, timeLoop, oldSol); // dynamic
    } else {
        assembler = std::make_shared<Assembler>(std::make_tuple(soilProblem, rootProblem),
            std::make_tuple(soilGridGeometry, rootGridGeometry),
            std::make_tuple(soilGridVariables, rootGridVariables),
            couplingManager); // static
    }

    // the linear solver
    using LinearSolver = BlockDiagILU0BiCGSTABSolver;
    auto linearSolver = std::make_shared<LinearSolver>();

    // the non-linear solver
    using NewtonSolver = MultiDomainNewtonSolver<Assembler, LinearSolver, CouplingManager>;
    NewtonSolver nonLinearSolver(assembler, linearSolver, couplingManager);

    std::cout << "\ni plan to actually start \n" << std::flush;
    if (tEnd > 0) // dynamic
    {
        std::cout << "a time dependent model\n\n" << std::flush;
        timeLoop->start();
        do {

            double t = timeLoop->time(); // dumux time
            double dt = timeLoop->timeStepSize(); // dumux time step
            rootProblem->setTime(t, dt); // pass current time to the root problem
            rootProblem->postTimeStep(sol[rootDomainIdx], *rootGridVariables);
            rootProblem->writeTranspirationRate(); // add transpiration data into the text file
            soilProblem->setTime(t, dt);
            soilProblem->postTimeStep(sol[soilDomainIdx], *soilGridVariables);
            soilProblem->writeBoundaryFluxes();

            if (simtype==Properties::rootbox) {
                if (grow) {
                    double dt_growth = t + initialTime*24*3600 - growth->simTime(); // growth->simTime() includes the initial time [s]
                    if (dt_growth > 0.) {

                        std::cout << "grow "<<dt_growth<<" "<<t <<" "<< growth->simTime() <<"\n"<< std::flush;

                        gridGrowth->grow(dt_growth);
                        checkConfinement(t);
                        rootProblem->spatialParams().updateParameters(*growth);
                        rootGridVariables->updateAfterGridAdaption(sol[rootDomainIdx]); // update the secondary variables

                        couplingManager->updateAfterGridAdaption(soilGridGeometry, rootGridGeometry);
                        couplingManager->init(soilProblem, rootProblem, sol); // recompute coupling maps
                        couplingManager->updateSolution(sol); // update the solution vector for the coupling manager

                        soilProblem->computePointSourceMap(); // recompute the coupling sources
                        rootProblem->computePointSourceMap(); // recompute the coupling sources

                        assembler->updateAfterGridAdaption();
                        oldSol[rootDomainIdx] = sol[rootDomainIdx]; // update old solution to new grid

                        std::cout << "grew \n"<< std::flush;
                    }
                }
            }
            // set previous solution for storage evaluations
            assembler->setPreviousSolution(oldSol);

            nonLinearSolver.solve(sol, *timeLoop);

            soilControl(*soilGridGeometry, *soilGridVariables, sol[soilDomainIdx], oldSol[soilDomainIdx], t, dt); //debugging soil water content

            // make the new solution the old solution
            oldSol = sol;
            soilGridVariables->advanceTimeStep();
            rootGridVariables->advanceTimeStep();

            // update the saturation vector
            // updateSaturation(saturation, *soilGridGeoemtry, *soilGridVariables, sol[soilDomainIdx]);

            timeLoop->advanceTimeStep(); // advance to the time loop to the next step

            if ((timeLoop->isCheckPoint()) || (timeLoop->finished())) { // write vtk output (only at check points)
                if (grow) { // prepare static fields also
                    rootProblem->userData("radius", sol[rootDomainIdx]);
                    rootProblem->userData("order", sol[rootDomainIdx]);
                    rootProblem->userData("id", sol[rootDomainIdx]);
                    rootProblem->userData("initialPressure", sol[rootDomainIdx]);
                }
                rootProblem->userData("pXylem", sol[rootDomainIdx]); // xylem pressure head [cm]
                rootProblem->userData("axialFlux", sol[rootDomainIdx]);
                rootProblem->userData("radialFlux", sol[rootDomainIdx]);
                rootProblem->userData("age", sol[rootDomainIdx]); // age changes with time
                rootProblem->userData("kr", sol[rootDomainIdx]);  // conductivities change with age
                rootProblem->userData("kx", sol[rootDomainIdx]);
                rootProblem->updateSoilPressure(); // soil pressure head around the segments [cm]
                rootVtkWriter.write(timeLoop->time());
                soilVtkWriter.write(timeLoop->time());
            }
            soilProblem->computeSourceIntegral(sol[soilDomainIdx], *soilGridVariables);
            rootProblem->computeSourceIntegral(sol[rootDomainIdx], *rootGridVariables);
            std::cout << "\n";

            timeLoop->reportTimeStep();  // report statistics of this time step
            timeLoop->setTimeStepSize(nonLinearSolver.suggestTimeStepSize(timeLoop->timeStepSize())); // set new dt as suggested by the newton solver

        } while (!timeLoop->finished());

        timeLoop->finalize();

    } else { // static

        std::cout << "a static model \n\n" << std::flush;

        assembler->setPreviousSolution(oldSol); // set previous solution for storage evaluations

        nonLinearSolver.solve(sol); // solve the non-linear system

        // write outputs
        rootProblem->userData("pXylem", sol[rootDomainIdx]); // xylem pressure head [cm]
        rootProblem->userData("axialFlux", sol[rootDomainIdx]);
        rootProblem->userData("radialFlux", sol[rootDomainIdx]);
        rootProblem->userData("age", sol[rootDomainIdx]); // prepare fields
        rootProblem->userData("kr", sol[rootDomainIdx]);  // conductivities change with age
        rootProblem->userData("kx", sol[rootDomainIdx]);
        rootProblem->updateSoilPressure(); // soil pressure head around the segments [cm]
        rootVtkWriter.write(1); // write vtk output
        soilVtkWriter.write(1);
        rootProblem->postTimeStep(sol[rootDomainIdx], *rootGridVariables);
        rootProblem->writeTranspirationRate(); // add transpiration data into the text file
        soilProblem->postTimeStep(sol[soilDomainIdx], *soilGridVariables);
        soilProblem->writeBoundaryFluxes();
    }

    ////////////////////////////////////////////////////////////
    // finalize, print dumux message to say goodbye
    ////////////////////////////////////////////////////////////

    // print dumux end message
    if (mpiHelper.rank() == 0) {
        Parameters::print();
    }

    return 0;
} // end main
catch (Dumux::ParameterException &e) {
    std::cerr << std::endl << e << " ---> Abort!" << std::endl;
    return 1;
} catch (Dune::DGFException & e) {
    std::cerr << "DGF exception thrown (" << e <<
        "). Most likely, the DGF file name is wrong "
        "or the DGF file is corrupted, "
        "e.g. missing hash at end of file or wrong number (dimensions) of entries." << " ---> Abort!" << std::endl;
    return 2;
} catch (Dune::Exception &e) {
    std::cerr << "Dune reported error: " << e << " ---> Abort!" << std::endl;
    return 3;
} catch (std::exception &e) {
    std::cerr << "Unknown exception thrown: " << e.what() << " ---> Abort!" << std::endl;
    return 4;
}

