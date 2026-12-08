classdef TriBasisFunctionTest < matlab.unittest.TestCase
    % Check local basis values and derivatives in physical coordinates.
   
    methods(Test)
        
        function constant2D(testCase)
            % The single P0 shape function equals one everywhere in the triangle.
            t_x = 1.3;
            t_y = 0.8;
            vertices = [0, 0;
                        t_x, 0;
                        0, t_y];
            
            basisFun = LocalTriBasisFunction(0);
            
            actSolution = basisFun.evaluate(0.2,0.3,vertices,0,0);
            expSolution = 1;
            testCase.verifyEqual(actSolution,expSolution);
            
        end
        
        function lagrangeLinear2D(testCase)
            % On this right triangle the P1 values are the barycentric
            % coordinates [1 - x/t_x - y/t_y; x/t_x; y/t_y].
            t_x = 1.3;
            t_y = 0.8;
            vertices = [0, 0;
                        t_x, 0;
                        0, t_y];
            
            basisFun = LocalTriBasisFunction(1);
            
            actSolution = basisFun.evaluate(0.2,0.3,vertices,0,0);
            expSolution = [0.471153846153846;
                           0.153846153846154;
                           0.375000000000000];
            testCase.verifyEqual(actSolution,expSolution,"AbsTol",1e-15);
            
        end
        
        function lagrangeQuadratic2D(testCase)
            % With barycentric coordinates L_i, the vertex functions are
            % L_i*(2*L_i-1). Edge functions are 4*L_i*L_j in order 12, 23, 31.
            t_x = 1.3;
            t_y = 0.8;
            vertices = [0, 0;
                        t_x, 0;
                        0, t_y];
            
            basisFun = LocalTriBasisFunction(2);
            
            actSolution = basisFun.evaluate(0.2,0.3,vertices,0,0);
            expSolution = [-0.027181952662722;
                           -0.106508875739645;
                           -0.093750000000000;
                            0.289940828402367;
                            0.230769230769231;
                            0.706730769230769;
                           ];
            testCase.verifyEqual(actSolution,expSolution,"AbsTol",1e-15);
            
            % The x and y derivative vectors include the physical scaling
            % factors 1/t_x and 1/t_y from this axis-aligned triangle.
            actSolution = basisFun.evaluate(0.2,0.3,vertices,1,0);
            expSolution = [-0.680473372781065;
                           -0.295857988165680;
                            0;
                            0.976331360946745;
                            1.153846153846154;
                           -1.153846153846154
                           ];
            testCase.verifyEqual(actSolution,expSolution,"AbsTol",1e-15);
            
            actSolution = basisFun.evaluate(0.2,0.3,vertices,0,1);
            expSolution = [-1.105769230769231;
                            0;
                            0.625000000000000;
                           -0.769230769230770;
                            0.769230769230770;
                            0.480769230769231
                           ];
            testCase.verifyEqual(actSolution,expSolution,"AbsTol",1e-15);
            
        end

        function zeroDerivatives(testCase)
            % P0 is constant, so its first and second derivatives vanish.
            % P1 and CR are linear, so only their second derivatives must vanish.
            v = [0,0; 2,1; 1,2];
            for type = [0,1,3]  % P0, P1, CR
                basis = LocalTriBasisFunction(type);
                degree = double(type ~= 0);
                % One entry per basis function gives a scalar for P0 and a
                % 3-by-1 column for P1 and CR. verifyEqual checks the size too.
                expected = zeros(1+2*degree,1);
                for total = (degree+1):2
                    % Splitting the total order between x and y includes the mixed derivative.
                    for dx = 0:total
                        testCase.verifyEqual(basis.evaluate(1,1,v,dx,total-dx),expected);
                    end
                end
            end
        end

        function invalidInputs(testCase)
            % Check the error identifiers so a failure in another part of
            % the evaluation cannot accidentally satisfy these assertions.
            v = [0,0; 1,0; 0,1];
            basis = LocalTriBasisFunction(1);
            % A basis type must be a single code from 0 to 3.
            testCase.verifyError(@() LocalTriBasisFunction(4),'FEM:Basis:InvalidType');
            testCase.verifyError(@() LocalTriBasisFunction([0,1]),'FEM:Basis:InvalidType');
            % Orders must be nonnegative integers. The pair (2,1) exceeds total order two.
            testCase.verifyError(@() basis.evaluate(0,0,v,-1,0),'FEM:Basis:InvalidOrder');
            testCase.verifyError(@() basis.evaluate(0,0,v,0,0.5),'FEM:Basis:InvalidOrder');
            testCase.verifyError(@() basis.evaluate(0,0,v,2,1),'FEM:Basis:InvalidOrder');
            % With the first two vertices fixed, [2,0] gives zero area.
            % Inf and NaN each make the coordinate map undefined.
            for badVertex = {[2,0], [0,Inf], [NaN,1]}
                bad = [v(1:2,:); badVertex{1}];
                testCase.verifyError(@() basis.evaluate(0,0,bad,0,0),'FEM:Basis:InvalidTriangle');
            end
        end

        function clockwiseCRMidpoints(testCase)
            % These clockwise vertices give a negative Jacobian determinant.
            % The triangle still has nonzero area and must be accepted.
            v = [0,0; 0,2; 1,0];
            mids = (v + v([2,3,1],:))/2;  % Edges 12, 23, 31
            basis = LocalTriBasisFunction(3);
            % Column k gives all three basis values at midpoint k. A swapped
            % edge index puts the one in the wrong row and fails the check.
            expected = eye(3);
            for edge = 1:3
                phi = basis.evaluate(mids(edge,1),mids(edge,2),v,0,0);
                testCase.verifyEqual(phi,expected(:,edge));
            end
        end
        
    end
end

