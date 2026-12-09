function [lhsMatrix,rhsVector] = assembleSteadyStokesSystem(solver)
% Assemble the steady Stokes operator and load in [u1; u2; p] order.
% The caller supplies the viscosity and body force and applies its boundary conditions.

P = solver.meshInfo.P;
T = solver.meshInfo.T;

% element size
uTrialEleSize = solver.uTrialElementInfo.numLocal;
uTestEleSize = solver.uTestElementInfo.numLocal;
pTrialEleSize = solver.pTrialElementInfo.numLocal;
pTestEleSize = solver.pTestElementInfo.numLocal;

% block matrix index
rowSize = solver.uTestElementInfo.numPoints;
colSize = solver.uTrialElementInfo.numPoints;
pRowSize = solver.pTestElementInfo.numPoints;
pColSize = solver.pTrialElementInfo.numPoints;

% index and value to generate sparse(lhs)
computeASize = (uTestEleSize*2 + pTestEleSize)*(uTrialEleSize*2 + pTrialEleSize);
A_i = zeros(solver.numElements * computeASize, 1);
A_j = zeros(solver.numElements * computeASize, 1);
A_k = zeros(solver.numElements * computeASize, 1);

% index and value to generate sparse(rhs)
computebSize = uTestEleSize*2;
b_i = zeros(solver.numElements * computebSize, 1);
b_j = ones(solver.numElements * computebSize,1);
b_k = zeros(solver.numElements * computebSize, 1);

% iterate elements
for i = 1:solver.numElements

    vertices = P(T(i,:),:);

    % A index
    tmp1(:,1) = solver.uTestElementInfo.T(i,:);
    tmp2(:,1) = solver.pTestElementInfo.T(i,:);
    tmp3 = [tmp1;tmp1+rowSize;tmp2+2*rowSize];
    TA_test = kron(ones(2*uTestEleSize + pTestEleSize,1),tmp3);

    tmp4(:,1) = solver.uTrialElementInfo.T(i,:);
    tmp5(:,1) = solver.pTrialElementInfo.T(i,:);
    tmp6 = [tmp4;tmp4+colSize;tmp5+2*colSize];
    TA_trial = kron(tmp6,ones(2*uTrialEleSize + pTrialEleSize,1));

    % Viscous terms from the symmetric velocity gradient.
    A1 = solver.uuComputeMethod.computeLhs(vertices,solver.fMu,1,0,1,0);
    A2 = solver.uuComputeMethod.computeLhs(vertices,solver.fMu,0,1,0,1);
    A3 = solver.uuComputeMethod.computeLhs(vertices,solver.fMu,1,0,0,1);

    % Pressure-divergence coupling: -integral(p * div(v)).
    A5 = solver.puComputeMethod.computeLhs(vertices,@(x,y) -1,0,0,1,0);
    A6 = solver.puComputeMethod.computeLhs(vertices,@(x,y) -1,0,0,0,1);

    A = [2*A1+A2,      A3, A5;
             A3', A1+2*A2, A6;
             A5',     A6', zeros(pTestEleSize,pTrialEleSize)];

    AIndex = (i-1)*computeASize+1 : i*computeASize;

    % element matrix to total matrix
    A_i(AIndex) = TA_test;
    A_j(AIndex) = TA_trial;
    A_k(AIndex) = A;

    % b index
    Tbu_test(:,1) = solver.uTestElementInfo.T(i,:);
    b1 = solver.uuComputeMethod.computeRhs(vertices,solver.f1,0,0);
    b2 = solver.uuComputeMethod.computeRhs(vertices,solver.f2,0,0);
    b = [b1;b2];

    bIndex = (i-1)*computebSize+1 : i*computebSize;

    % element vector to total vector
    b_i(bIndex) = [Tbu_test;Tbu_test + rowSize];
    b_k(bIndex) = b;

end

lhsMatrix = sparse(A_i,A_j,A_k,rowSize*2 + pRowSize,colSize*2 + pColSize);
rhsVector = sparse(b_i,b_j,b_k,rowSize*2 + pRowSize,1);

end
