function [AN,bN] = generateNonlinearPart(obj,preSol)
[AN,bN] = obj.assembleConvectionTerms(preSol);
end

