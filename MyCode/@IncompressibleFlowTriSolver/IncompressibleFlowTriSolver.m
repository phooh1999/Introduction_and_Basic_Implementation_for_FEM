classdef (Abstract) IncompressibleFlowTriSolver < handle
    % Triangular mixed finite element spaces for velocity [u1; u2] and pressure.

    properties
        meshInfo
        numElements
        boundaryInfo

        uTrialElementInfo
        uTestElementInfo
        pTrialElementInfo
        pTestElementInfo
        uuComputeMethod
        puComputeMethod

        fMu
        f1
        f2
        boundF1
        boundF2

        lhsMatrix
        rhsVector
        femSolution
    end

    methods (Access = protected)
        function obj = IncompressibleFlowTriSolver(mesh,uTrialElement,uTestElement, ...
                pTrialElement,pTestElement,boundary,uTrial,uTest,pTrial,pTest, ...
                gauss,mu,g1,g2,bf1,bf2)
            checkGalerkinSpace(uTrialElement,uTestElement,uTrial,uTest,'velocity');
            checkGalerkinSpace(pTrialElement,pTestElement,pTrial,pTest,'pressure');

            obj.meshInfo = mesh;
            obj.numElements = mesh.numElements;
            obj.boundaryInfo = boundary;
            obj.uTrialElementInfo = uTrialElement;
            obj.uTestElementInfo = uTestElement;
            obj.pTrialElementInfo = pTrialElement;
            obj.pTestElementInfo = pTestElement;

            obj.uuComputeMethod = TriElementCompute(uTrial,uTest,gauss);
            obj.puComputeMethod = TriElementCompute(pTrial,uTest,gauss);
            obj.fMu = mu;
            obj.f1 = g1;
            obj.f2 = g2;
            obj.boundF1 = bf1;
            obj.boundF2 = bf2;
        end

        [lhsMatrix,rhsVector] = assembleSteadyStokesSystem(solver);
        [AN,bN] = assembleConvectionTerms(obj,preSol);

        function storeSolution(obj,x)
            nU = obj.uTrialElementInfo.numPoints;
            nP = obj.pTrialElementInfo.numPoints;
            solution.u1 = x(1:nU);
            solution.u2 = x(nU+1:2*nU);
            solution.p = x(2*nU+1:2*nU+nP);
            obj.femSolution = solution;
        end
    end
end
