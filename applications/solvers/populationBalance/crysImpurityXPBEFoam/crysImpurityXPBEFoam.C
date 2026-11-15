/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM and is distributed under the GNU General
    Public License, version 3 or later.

Application
    crysImpurityXPBEFoam

Description
    Transient incompressible flow solver coupled to a bivariate population
    balance in crystal size L and normalized impurity content x = r/rMax,
    solute transport and impurity transport. The momentum, pressure,
    temperature and species equations are shared with crysImpurityPBEFoam.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "localEulerDdtScheme.H"
#include "EulerDdtScheme.H"
#include "fvcSmooth.H"
#include "crysImpurityPopulationBalanceX.H"
#include "solutionSaturationModel.H"
#include "Function1.H"

#include <cmath>

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient incompressible flow with bivariate crystal and impurity "
        "population-balance transport"
    );

    #include "postProcess.H"
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "createUfIfPresent.H"

    turbulence->validate();

    if (LTS)
    {
        FatalErrorInFunction
            << "crysImpurityXPBEFoam requires a single global time step so "
            << "that crystal and dissolved-species transfers remain "
            << "conservative; local time stepping is not supported."
            << exit(FatalError);
    }

    const word velocityDdtScheme
    (
        mesh.ddtScheme("ddt(" + U.name() + ')')
    );

    if (mesh.dynamic() && velocityDdtScheme != "Euler")
    {
        FatalErrorInFunction
            << "A dynamic mesh requires ddt(U) Euler in "
            << "system/fvSchemes. The relative flux meshPhi must use the "
            << "same Euler geometry update as the bivariate moments, C and "
            << "Ci, but the selected ddt(U) scheme is '"
            << velocityDdtScheme << "'."
            << exit(FatalError);
    }

    if (!LTS)
    {
        #include "CourantNo.H"
        #include "setInitialDeltaT.H"
    }

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readDyMControls.H"

        if (LTS)
        {
            #include "setRDeltaT.H"
        }
        else
        {
            #include "CourantNo.H"
            #include "setDeltaT.H"
        }

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        while (solveFlow && pimple.loop())
        {
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                mesh.controlledUpdate();

                if (mesh.changing())
                {
                    MRF.update();

                    if (correctPhi)
                    {
                        phi = mesh.Sf() & Uf();
                        #include "correctPhi.H"
                        fvc::makeRelative(phi, U);
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            #include "UEqn.H"

            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                laminarTransport.correct();
                turbulence->correct();
            }
        }

        if (temperatureMode == "transport")
        {
            #include "TEqn.H"
        }
        else
        {
            const scalar imposedTemperature =
                prescribedTemperature->value(runTime.value());

            if
            (
                !std::isfinite(imposedTemperature)
             || imposedTemperature <= 0
            )
            {
                FatalErrorInFunction
                    << "prescribedTemperature must be finite and positive, "
                    << "but is " << imposedTemperature << " K at t = "
                    << runTime.value() << " s." << exit(FatalError);
            }

            T =
                dimensionedScalar
                (
                    "prescribedTemperature",
                    dimTemperature,
                    imposedTemperature
                );
            T.correctBoundaryConditions();
        }

        #include "updateSaturation.H"

        populationBalance->solve();

        #include "CEqn.H"
        #include "CiEqn.H"

        populationBalance->correctAdsorption();

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //
