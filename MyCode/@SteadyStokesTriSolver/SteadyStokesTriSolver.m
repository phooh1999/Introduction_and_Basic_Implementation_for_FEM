classdef SteadyStokesTriSolver < IncompressibleFlowTriSolver

    methods
        function obj = SteadyStokesTriSolver(mesh,uTrialElement,uTestElement, ...
                pTrialElement,pTestElement,boundary,uTrial,uTest,pTrial,pTest, ...
                gauss,mu,g1,g2,bf1,bf2)
            obj@IncompressibleFlowTriSolver(mesh,uTrialElement,uTestElement, ...
                pTrialElement,pTestElement,boundary,uTrial,uTest,pTrial,pTest, ...
                gauss,mu,g1,g2,bf1,bf2);
        end

        generateEquations(obj);
        boundaryConditions(obj);
        fixPressure(obj,funRefp,index);

        function solve(obj)
            x = obj.lhsMatrix \ obj.rhsVector;
            obj.storeSolution(x);
        end
    end
end

