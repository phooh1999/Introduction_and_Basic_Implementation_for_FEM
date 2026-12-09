function generatePT(obj, domain, steps, type)
% 1: 2D Lagrange linear FE
% 2: 2D Lagrange quadratic FE
% 3: 2D Crouzeix Raviart FE
% Use linspace so boundary coordinates match the domain endpoints exactly.

%% 2D Lagrange linear FE
if type == 1
    N = [steps.x, steps.y];
    
    r_n = N(2)+1;
    c_n = N(1)+1;
    
    number_of_nodes = r_n*c_n;
    number_of_elements = 2*N(1)*N(2);
    
    P = zeros(2,number_of_nodes);
    T = zeros(3,number_of_elements);
    xNodes = linspace(domain.x(1),domain.x(2),c_n);
    yNodes = linspace(domain.y(1),domain.y(2),r_n);
    
    for i = 1:r_n
        for j = 1:c_n
            n = (j-1)*r_n+i;
            P(1,n) = xNodes(j);
            P(2,n) = yNodes(i);
        end
    end
    
    for i = 1:N(1)
        for j = 1:N(2)
            index = (i-1)*2*N(2) + (j-1)*2;
            T(:,index+1) = [(i-1)*r_n+j;i*r_n+j;(i-1)*r_n+j+1];
            T(:,index+2) = [(i-1)*r_n+j+1;i*r_n+j;i*r_n+j+1];
        end
    end
    
    P = P';
    T = T';

%% 2D Lagrange quadratic FE
elseif type == 2
    N = [steps.x, steps.y];
    
    r_n = 2*N(2)+1;
    c_n = 2*N(1)+1;
    
    number_of_nodes = r_n*c_n;
    number_of_elements = 2*N(1)*N(2);
    
    P = zeros(2,number_of_nodes);
    T = zeros(6,number_of_elements);
    xNodes = linspace(domain.x(1),domain.x(2),c_n);
    yNodes = linspace(domain.y(1),domain.y(2),r_n);
    
    for i = 1:r_n
        for j = 1:c_n
            n = (j-1)*r_n+i;
            P(1,n) = xNodes(j);
            P(2,n) = yNodes(i);
        end
    end
    
    for i = 1:N(1)
        for j = 1:N(2)
            index = (i-1)*2*N(2) + (j-1)*2;
            vertice = 2*(i-1)*r_n+2*(j-1)+1;
            T(:,index+1) = [vertice;vertice+2*r_n;vertice+2;vertice+r_n;vertice+r_n+1;vertice+1];
            T(:,index+2) = [vertice+2;vertice+2*r_n;vertice+2*r_n+2;vertice+r_n+1;vertice+2*r_n+1;vertice+r_n+2];
        end
    end
    
    P = P';
    T = T';

%% 2D Crouzeix Raviart FE
elseif type == 3
    N1 = steps.x;        N2 = steps.y;
    % Odd indices give grid lines and even indices lie halfway between them.
    xNodes = linspace(domain.x(1),domain.x(2),2*N1+1);
    yNodes = linspace(domain.y(1),domain.y(2),2*N2+1);
    
    number_of_nodes = N2*(N1+1) + N1*(2*N2+1);
    number_of_elements = 2*N1*N2;
    
    P = zeros(number_of_nodes,2);
    T = zeros(number_of_elements,3);
    
    for i = 0 : N1
        for j = 1 : N2
            P(i*(3*N2+1)+j,1) = xNodes(2*i+1);
            P(i*(3*N2+1)+j,2) = yNodes(2*j);
        end
    end
    
    for i = 1 : N1
        for k = 1 : (2*N2+1)
            P((3*i-2)*N2+i-1+k,1) = xNodes(2*i);
            P((3*i-2)*N2+i-1+k,2) = yNodes(k);
        end
    end
    
    for i = 1 : N1
        for j = 1 : N2
            T((i-1)*2*N2+2*j-1,1) = (i-1)*(3*N2+1) + N2 + 2*j - 1;
            T((i-1)*2*N2+2*j-1,2) = (i-1)*(3*N2+1) + N2 + 2*j;
            T((i-1)*2*N2+2*j-1,3) = (i-1)*(3*N2+1) + j;
            
            T((i-1)*2*N2+2*j,1) = (i-1)*(3*N2+1) + N2 + 2*j;
            T((i-1)*2*N2+2*j,2) = i*(3*N2+1) + j;
            T((i-1)*2*N2+2*j,3) = (i-1)*(3*N2+1) + N2 + 2*j + 1;
        end
    end
else
    warning('Wrong TYPE of mesh!');
    return
end

% Store the finished mesh and update its counts together.
obj.P = P;
obj.T = T;
obj.type = type;
obj.numPoints = size(P,1);
obj.numElements = size(T,1);
obj.numLocal = size(T,2);

end

