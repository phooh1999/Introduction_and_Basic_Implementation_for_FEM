classdef UnsteadyStokesTriSolver < UnsteadyIncompressibleFlowTriSolver

    methods
        function obj = UnsteadyStokesTriSolver(mesh,uTrialElement,uTestElement, ...
                pTrialElement,pTestElement,boundary,uTrial,uTest,pTrial,pTest, ...
                gauss,mu,g1,g2,bf1,bf2)
            obj@UnsteadyIncompressibleFlowTriSolver(mesh,uTrialElement,uTestElement, ...
                pTrialElement,pTestElement,boundary,uTrial,uTest,pTrial,pTest, ...
                gauss,mu,g1,g2,bf1,bf2);
        end

        solve(obj,x0,t0,t1,dt,theta);
    end
end

