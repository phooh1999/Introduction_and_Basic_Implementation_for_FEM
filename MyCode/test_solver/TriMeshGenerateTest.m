function TriMeshGenerateTest(type)
% Visually inspect global degree-of-freedom numbering on a 4-by-5 grid.
% Use type 1 for P1 vertices, 2 for P2 vertices and edge midpoints,
% or 3 for CR edge midpoints. This function has no automated assertions.

problemDomain.x = [0,1];
problemDomain.y = [0,1];

partitionSteps.x = 4;
partitionSteps.y = 5;

% The P1 mesh supplies triangle outlines. The selected element supplies
% the points and global indices overlaid on those outlines.
mesh = TriMeshGenerate(problemDomain, partitionSteps, 1);
element = TriMeshGenerate(problemDomain, partitionSteps, type);

% Construct the matching boundary data. Its markers are not shown or checked.
boundary = TriMeshBoundary(partitionSteps, type);

hold on
axis off

x = element.P(:,1);
y = element.P(:,2);

trimesh(mesh.T(:,1:3), mesh.P(:,1), mesh.P(:,2));
scatter(x,y);

for i = 1:max(size(x))
    c = num2str(i);
    text(x(i), y(i),c);
end

end