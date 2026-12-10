function [AN,bN] = assembleConvectionTerms(obj,preSol)
% Assemble the Newton matrix of (u . grad)u and its load at preSol.
% Only the velocity entries of the mixed vector [u1; u2; p] enter these terms.

P = obj.meshInfo.P;
T = obj.meshInfo.T;

% element size
uTrialEleSize = obj.uTrialElementInfo.numLocal;
uTestEleSize = obj.uTestElementInfo.numLocal;

% block matrix index
rowSize = obj.uTestElementInfo.numPoints;
colSize = obj.uTrialElementInfo.numPoints;
pRowSize = obj.pTestElementInfo.numPoints;
pColSize = obj.pTrialElementInfo.numPoints;

% index and value to generate sparse(lhs)
computeASize = (uTestEleSize*2)*(uTrialEleSize*2);
A_i = zeros(obj.numElements * computeASize, 1);
A_j = zeros(obj.numElements * computeASize, 1);
A_k = zeros(obj.numElements * computeASize, 1);

% index and value to generate sparse(rhs)
computebSize = uTestEleSize*2;
b_i = zeros(obj.numElements * computebSize,1);
b_j = ones(obj.numElements * computebSize,1);
b_k = zeros(obj.numElements * computebSize,1);

% Tabulate the velocity bases on the reference triangle. Each column is one
% quadrature point. Only the trial derivatives enter the convection terms.
trial = obj.uuComputeMethod.trialFun;
test = obj.uuComputeMethod.testFun;
quad = obj.uuComputeMethod.quadrature2D;
numQuad = size(quad.lroots,1);
phi = zeros(uTrialEleSize,numQuad);
dPhiDxi = zeros(uTrialEleSize,numQuad);
dPhiDeta = zeros(uTrialEleSize,numQuad);
testPhi = zeros(uTestEleSize,numQuad);
for q = 1:numQuad
    xi = quad.lroots(q,1);
    eta = quad.lroots(q,2);
    phi(:,q) = trial.refBasisFun(xi,eta,0,0);
    dPhiDxi(:,q) = trial.refBasisFun(xi,eta,1,0);
    dPhiDeta(:,q) = trial.refBasisFun(xi,eta,0,1);
    testPhi(:,q) = test.refBasisFun(xi,eta,0,0);
end

if ~isnumeric(P) || ~isreal(P) || ~ismatrix(P) || size(P,2) ~= 2 || size(T,2) < 3
    error('FEM:Basis:InvalidTriangle','Expected triangle vertices as rows of real x,y coordinates.');
end
if isinteger(P)
    P = double(P);
end

% iterate elements
for i = 1:obj.numElements

    vertices = P(T(i,:),:);
    % Map reference gradients with J^(-T). The quadrature weights sum to
    % one, so their physical scale is the triangle area, abs(detJ)/2.
    J = (vertices(2:3,:) - vertices(1,:)).';
    detJ = J(1,1)*J(2,2) - J(1,2)*J(2,1);
    if ~isfinite(detJ) || detJ == 0
        error('FEM:Basis:InvalidTriangle','Triangle vertices must be finite and noncollinear.');
    end
    dPhiDx = (J(2,2)*dPhiDxi - J(2,1)*dPhiDeta) / detJ;
    dPhiDy = (J(1,1)*dPhiDeta - J(1,2)*dPhiDxi) / detJ;
    weightedTest = testPhi .* (abs(detJ)/2 * quad.weight.');

    % Interpolate the previous Newton velocity and its physical derivatives.
    solIndex = obj.uTrialElementInfo.T(i,:);
    femSolu1 = preSol(solIndex,1);
    femSolu2 = preSol(solIndex + colSize,1);
    u1 = femSolu1' * phi;
    u2 = femSolu2' * phi;
    u1_x = femSolu1' * dPhiDx;
    u1_y = femSolu1' * dPhiDy;
    u2_x = femSolu2' * dPhiDx;
    u2_y = femSolu2' * dPhiDy;

    % A index
    tmp1(:,1) = obj.uTestElementInfo.T(i,:);
    tmp2 = [tmp1;tmp1+rowSize];
    TA_test = kron(ones(2*uTestEleSize,1),tmp2);

    tmp3(:,1) = obj.uTrialElementInfo.T(i,:);
    tmp4 = [tmp3;tmp3+colSize];
    TA_trial = kron(tmp4,ones(2*uTrialEleSize,1));

    % Each product sums test_i * coefficient * trial_j over quadrature points.
    AN1 = (weightedTest .* u1_x) * phi';
    AN2 = (weightedTest .* u1)   * dPhiDx';
    AN3 = (weightedTest .* u2)   * dPhiDy';
    AN4 = (weightedTest .* u1_y) * phi';
    AN5 = (weightedTest .* u2_x) * phi';
    AN6 = (weightedTest .* u2_y) * phi';


    AN = [AN1+AN2+AN3, AN4;
          AN5, AN6+AN2+AN3];

    AIndex = (i-1)*computeASize+1 : i*computeASize;

    % element matrix to total matrix
    A_i(AIndex) = TA_test;
    A_j(AIndex) = TA_trial;
    A_k(AIndex) = AN;

    % b index
    Tbu_test(:,1) = obj.uTestElementInfo.T(i,:);

    % element vector
    bN1 = weightedTest * (u1 .* u1_x).';
    bN2 = weightedTest * (u2 .* u1_y).';
    bN3 = weightedTest * (u1 .* u2_x).';
    bN4 = weightedTest * (u2 .* u2_y).';
    b = [bN1+bN2;bN3+bN4];

    bIndex = (i-1)*computebSize+1 : i*computebSize;

    % element vector to total vector
    b_i(bIndex) = [Tbu_test;Tbu_test + rowSize];
    b_k(bIndex) = b;

end

AN = sparse(A_i,A_j,A_k,rowSize*2 + pRowSize,colSize*2 + pColSize);
bN = sparse(b_i,b_j,b_k,rowSize*2 + pRowSize,1);

end
