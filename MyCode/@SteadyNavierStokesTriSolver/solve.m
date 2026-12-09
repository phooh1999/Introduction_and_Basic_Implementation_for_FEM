function solve(obj,iniSol,maxStep,rtol,atol)

% initial guess
preSol = iniSol;

% fix pressure
funRefp = @(x,y) -(2 - pi*sin(pi*x)) * cos(2*pi*y);

% Newton's iteration
for i = 1:maxStep
    
    [AN,bN] = generateNonlinearPart(obj,preSol);
    
    obj.lhsMatrix = obj.lhsLinearMatrix + AN;
    obj.rhsVector = obj.rhsLinearVector + bN;
    
    obj.boundaryConditions();
    
    % for Dirichlet boundary conditions
    % fix pressure at one point in the domain Omega
    obj.fixPressure(funRefp,1);
    
    sol = obj.lhsMatrix\obj.rhsVector;
    
    % error estimation
    Wq = rtol * abs(sol) + atol;
    scaledUpdate = abs(sol - preSol) ./ Wq;
    if any(~isfinite(sol)) || any(~isfinite(Wq)) || any(~isfinite(scaledUpdate))
        error('FEM:Newton:NonfiniteIteration', ...
            'Nonfinite solution, scale, or update at Newton iteration %d.',i);
    end
    
    preSol = sol;
    
    if max(scaledUpdate) < 1e-4
        break
    elseif i == maxStep
        fprintf('Newton iteration limit (%d) reached. Using the last iterate.\n',maxStep);
    end
    
end

uColSize = obj.uTrialElementInfo.numPoints;
pColSize = obj.pTrialElementInfo.numPoints;
solution.u1 = preSol(1:uColSize);
solution.u2 = preSol(uColSize+1:2*uColSize);
solution.p = preSol(2*uColSize+1:2*uColSize+pColSize);
obj.femSolution = solution;

end

