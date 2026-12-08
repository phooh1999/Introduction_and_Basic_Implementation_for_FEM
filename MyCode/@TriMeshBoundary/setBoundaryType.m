function setBoundaryType(obj,type,edge,coor)
% Set the boundary type for one component on one side of the mesh.
% type: -1 -> Dirichlet boundary
%       -2 -> Stress boundary
%       -3 -> Robin boundary

% edge: 1 -> left
%       2 -> top
%       3 -> right
%       4 -> bottom

% coor: 1 -> x
%       2 -> y

if ~(isnumeric(type) && isreal(type) && isscalar(type) && any(type == [-1,-2,-3]))
    error('FEM:Boundary:InvalidType','Expected boundary type -1, -2, or -3.');
end
if ~(isnumeric(edge) && isreal(edge) && isscalar(edge) && any(edge == (1:4)))
    error('FEM:Boundary:InvalidSide','Expected side 1 (left), 2 (top), 3 (right), or 4 (bottom).');
end
if ~(isnumeric(coor) && isreal(coor) && isscalar(coor) && any(coor == [1,2]))
    error('FEM:Boundary:InvalidComponent','Expected component 1 (x) or 2 (y).');
end

% Both tables group rows by side in the order left, top, right, bottom.
% partition(1:2) gives the x and y mesh counts. On a 2-by-3 mesh the four
% sides have [3,2,3,2] edges. Their last rows are [3,5,8,10], so the top
% side occupies rows 4:5. For node rows use partition(3:4) instead.
% P2 has twice as many node rows per side because it also has edge midpoints.
lastEdge = cumsum(obj.partition([2,1,2,1]));
firstEdge = [1, lastEdge(1:3)+1];
lastNode = cumsum(obj.partition([4,3,4,3]));
firstNode = [1, lastNode(1:3)+1];
obj.edges(firstEdge(edge):lastEdge(edge),coor) = type;
obj.nodes(firstNode(edge):lastNode(edge),coor) = type;

% Columns 4:5 hold the outward normal. For P1/P2 the first node is the
% lower-left corner, so both components are nonzero. For CR it is a left
% edge midpoint with normal [-1,0]. CR has no corner nodes to update.
if all(obj.nodes(1,4:5) ~= 0)
    % Each column below describes one corner, in the following order.
    % Corner       lower left    upper left    upper right    lower right
    % Owner side   left          top           right          bottom
    % Other side   bottom        left          top            right
    % corners holds node row numbers. owner and other hold edge row numbers.
    % The owner is the side that stores the corner node.
    corners = [firstNode(1), firstNode(2), lastNode(3), lastNode(4)];
    owner   = [firstEdge(1), firstEdge(2), lastEdge(3), lastEdge(4)];
    other   = [firstEdge(4), lastEdge(1), lastEdge(2), firstEdge(3)];
    % Start with the owner's marker. If the other edge is Dirichlet (-1),
    % the corner must also be Dirichlet for this component.
    marker = obj.edges(owner,coor);
    marker(obj.edges(other,coor) == -1) = -1;
    obj.nodes(corners,coor) = marker;
end

end

