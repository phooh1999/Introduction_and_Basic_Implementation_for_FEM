classdef TriQuadratureTest < matlab.unittest.TestCase
    % Compare the nine-point rule with integral2 on right triangles.
    % Each ymax describes the sloping edge in physical coordinates.
   
    methods(Test)
        
        function simpleQuad(testCase)
            % For area A = t_x*t_y/2, the integral of this linear function
            % is A*(t_x + 2*t_y)/3, its centroid value times the area.
            t_x = 1.3;
            t_y = 0.8;
            vertices = [0, 0;
                        t_x, 0;
                        0, t_y];
            ymax = @(x) t_y*(1 - x/t_x);
            quadFun = @(x, y) x + 2*y;
            
            m_quad = TriQuadrature(9);
            actSolution = m_quad.evaluate(quadFun, vertices);
            expSolution = integral2(quadFun, 0, t_x, 0, ymax);
            testCase.verifyEqual(actSolution,expSolution,"AbsTol",1e-10);
        end
        
        function squareQuad(testCase)
            % The exact integral of x^2 + 3*y^2 is A*(t_x^2 + 3*t_y^2)/6,
            % where A is the triangle area. The rule integrates quadratics exactly.
            t_x = 0.8;
            t_y = 1.3;
            vertices = [0, 0;
                        t_x, 0;
                        0, t_y];
            ymax = @(x) t_y.*(1 - x/t_x);
            quadFun = @(x, y) x.*x + 3*y.*y;
            
            m_quad = TriQuadrature(9);
            actSolution = m_quad.evaluate(quadFun, vertices);
            expSolution = integral2(quadFun, 0, t_x, 0, ymax);
            testCase.verifyEqual(actSolution,expSolution,"AbsTol",1e-10);
        end
        
        function exponentialQuad(testCase)
            % The exponential integrand is outside the polynomial exactness
            % range. The 1e-4 tolerance bounds absolute error for this example.
            t_x = 0.88;
            t_y = 1.88;
            vertices = [0, 0;
                        t_x, 0;
                        0, t_y];
            ymax = @(x) t_y.*(1 - x/t_x);
            quadFun = @(x, y) 2*exp(x) - exp(y);
            
            m_quad = TriQuadrature(9);
            actSolution = m_quad.evaluate(quadFun, vertices);
            expSolution = integral2(quadFun, 0, t_x, 0, ymax);
            testCase.verifyEqual(actSolution,expSolution,"AbsTol",1e-4);
        end
        
    end
end

