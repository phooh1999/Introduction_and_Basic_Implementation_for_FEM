classdef (Abstract) UnsteadyIncompressibleFlowTriSolver < IncompressibleFlowTriSolver
    % Spatial operators and time-dependent data used by transient flow solvers.

    properties
        MMatrix     % Velocity mass matrix in the full [u1; u2; p] system
        AMatrix     % Stokes operator in the same ordering
    end

    methods (Access = protected)
        function obj = UnsteadyIncompressibleFlowTriSolver(mesh,uTrialElement,uTestElement, ...
                pTrialElement,pTestElement,boundary,uTrial,uTest,pTrial,pTest, ...
                gauss,mu,g1,g2,bf1,bf2)
            obj@IncompressibleFlowTriSolver(mesh,uTrialElement,uTestElement, ...
                pTrialElement,pTestElement,boundary,uTrial,uTest,pTrial,pTest, ...
                gauss,mu,g1,g2,bf1,bf2);
        end
    end

    methods
        generateMatrix(obj);
        x0 = generateInitialVal(obj,fu1,fu2,fp);
        bVec = generateVector(obj,t);
        boundaryConditions(obj,t);
        fixPressure(obj,funRefp,index,time);
    end
end
