function checkGalerkinSpace(trialElement,testElement,trialBasis,testBasis,fieldName)
% A field uses the same basis functions and DOF numbering for trial and test.
% P1 and CR both have three local functions, so compare the element types too.
sameType = isequal(trialElement.type,trialBasis.type,testElement.type,testBasis.type);
if ~sameType || trialBasis.numBasis ~= size(trialElement.T,2) || ...
        testBasis.numBasis ~= size(testElement.T,2)
    error('FEM:Space:IncompatibleTrialTest', ...
        'The %s trial and test elements must use matching basis types and local DOF counts.',fieldName);
end

if ~isequal(trialElement.P,testElement.P) || ~isequal(trialElement.T,testElement.T)
    error('FEM:Space:IncompatibleTrialTest', ...
        'The %s trial and test spaces must use the same node coordinates and numbering in P and T.',fieldName);
end
end
