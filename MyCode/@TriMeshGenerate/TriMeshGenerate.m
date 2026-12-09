classdef TriMeshGenerate < handle

    properties
        P
        T
        numPoints
        numElements
        numLocal
    end
    
    methods
        function obj = TriMeshGenerate(domain, steps, type)
            generatePT(obj, domain, steps, type);
            obj.numPoints = size(obj.P,1);
            obj.numElements = size(obj.T,1);
            obj.numLocal = size(obj.T,2);
        end
    end

    methods (Static)
        function steps = partitionFromStep(domain,step)
            % Convert a uniform mesh spacing to whole numbers of cells.
            validateattributes(step,{'numeric'},{'real','scalar','finite','positive'});
            counts = [diff(domain.x), diff(domain.y)] / double(step);
            wholeCounts = round(counts);
            countTol = 1e-10;  % Allow rounding error in the cell counts.
            if any(~isfinite(counts) | wholeCounts < 1 | abs(counts-wholeCounts) > countTol)
                error('FEM:Mesh:NonIntegerPartition','Choose a step that divides both side lengths into whole numbers of cells.');
            end
            steps.x = wholeCounts(1);
            steps.y = wholeCounts(2);
        end
    end
end

