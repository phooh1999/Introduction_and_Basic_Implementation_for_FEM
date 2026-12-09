function generateLinearPart(obj)
[obj.lhsLinearMatrix,obj.rhsLinearVector] = assembleSteadyStokesSystem(obj);
end

