function solve(obj,x0,t0,t1,dt,theta,maxStep,rtol,atol,pressureNode)

if ~isfinite(dt) || dt <= 0 || ~isfinite(t0) || ~isfinite(t1) || t1 < t0
    error('FEM:Time:InvalidInterval','Use finite times with t1 >= t0 and a finite dt > 0.');
end

% A fixed step must cover the interval in a whole number of steps.
stepCount = (t1-t0)/dt;
N = round(stepCount);
stepTol = 1e-10;  % Allow this much rounding error in the step count.
if ~isfinite(stepCount) || (t1 > t0 && N == 0) || abs(stepCount - N) > stepTol
    error('FEM:Time:NonIntegerSteps','Choose dt so that (t1-t0)/dt is a whole number.');
end

lhsLinearMat = obj.MMatrix ./dt + theta .* obj.AMatrix;
rhsLinearMat = obj.MMatrix ./dt - (1-theta) .* obj.AMatrix;

x_m = x0;
b_m = obj.generateVector(t0);

% fix pressure at one point
funRefp = @(x,y,t) -(2 - pi*sin(pi*x)) * cos(2*pi*y)  * cos(2*pi*t);

% solve ODEs
for i = 1:N
    
    time = t0 + i*dt;
    if i == N
        time = t1;  % Evaluate the final loads and boundary values at t1.
    end
    
    b_m1 = obj.generateVector(time);
    x_m1 = x_m;
    
    % Newton's iteration
    for j = 1:maxStep
        [AN_m1,bN_m1] = obj.generateNonlinearPart(x_m1);

        if j == 1
            % The first guess is x_m, so bN_m1 is the convection term at t_m.
            rhsLinearVec = theta*b_m1 + (1-theta)*b_m - (1-theta)*bN_m1 + rhsLinearMat*x_m;
        end

        obj.lhsMatrix = lhsLinearMat + theta*AN_m1;
        obj.rhsVector = rhsLinearVec + theta*bN_m1;

        obj.boundaryConditions(time);

        % for Dirichlet boundary conditions
        % fix pressure at one point in the domain Omega
        obj.fixPressure(funRefp,pressureNode,time);

        sol = obj.lhsMatrix\obj.rhsVector;

        % error estimation
        Wq = rtol * abs(sol) + atol;
        scaledUpdate = abs(sol - x_m1) ./ Wq;
        if any(~isfinite(sol)) || any(~isfinite(Wq)) || any(~isfinite(scaledUpdate))
            error('FEM:Newton:NonfiniteIteration', ...
                'Nonfinite solution, scale, or update at time step %d (t = %g), Newton iteration %d.', ...
                i,time,j);
        end

        x_m1 = sol;

        if max(scaledUpdate) < 1e-4
            break
        elseif j == maxStep
            fprintf('Newton iteration limit (%d) reached at time step %d (t = %g). Using the last iterate.\n',maxStep,i,time);
        end
    
    end
    
    x_m = sol;
    b_m = b_m1;
    
end

uColSize = obj.uTrialElementInfo.numPoints;
pColSize = obj.pTrialElementInfo.numPoints;
solution.u1 = x_m(1:uColSize);
solution.u2 = x_m(uColSize+1:2*uColSize);
solution.p = x_m(2*uColSize+1:2*uColSize+pColSize);
obj.femSolution = solution;

end
