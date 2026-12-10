function generateLinearPart(obj)
[obj.lhsLinearMatrix,obj.rhsLinearVector] = obj.assembleSteadyStokesSystem();
end

