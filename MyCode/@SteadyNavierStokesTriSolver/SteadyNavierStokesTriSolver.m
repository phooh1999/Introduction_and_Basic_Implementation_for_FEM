classdef SteadyNavierStokesTriSolver < IncompressibleFlowTriSolver

    properties
        lhsLinearMatrix
        rhsLinearVector
    end

    methods
        function obj = SteadyNavierStokesTriSolver(mesh,uTrialElement,uTestElement, ...
                pTrialElement,pTestElement,boundary,uTrial,uTest,pTrial,pTest, ...
                gauss,mu,g1,g2,bf1,bf2)
            obj@IncompressibleFlowTriSolver(mesh,uTrialElement,uTestElement, ...
                pTrialElement,pTestElement,boundary,uTrial,uTest,pTrial,pTest, ...
                gauss,mu,g1,g2,bf1,bf2);
        end

        generateLinearPart(obj);
        [AN,bN] = generateNonlinearPart(obj,preSol);
        boundaryConditions(obj);
        fixPressure(obj,funRefp,index);
        solve(obj,iniSol,maxStep,rtol,atol);
    end
end

