classdef BasicOptimalControlLaw
    % BasicOptimalControlLaw Symbolic Solver of Simple OC Problems
    %
    %  Derives the first-order necessary conditions of an optimal control
    %  problem (calculus of variations / Pontryagin) with the Symbolic Math
    %  Toolbox:
    %    Hamiltonian    H = L + lambda' * f
    %    State eqs      dx/dt      =  dH/dlambda
    %    Costate eqs    dlambda/dt = -dH/dx
    %    Stationarity   dH/du = 0 (solved for u in OptimalControlLawCandidates)
    %    Transversality conditions on x(tf) and tf
    %
    %  Usage:
    %    ocl = BasicOptimalControlLaw(x, xf, tf, u, L, phi, psi, f, x0);
    %    ocl.Hamiltonian, ocl.CostateEqs, ocl.OptimalControlLawCandidates
    %    ocl.TranversalityCondition.diffX, ocl.TranversalityCondition.diffT
    %  See Examples/ for the minimum-time and Zermelo problems.
    %
    %  Constructor arguments (all symbolic):
    %  StateVector = [n x 1] Symbolic Vector of State VarNames
    %  TerminalStateVector = [n x 1] Symbolic Vector of Terminal State Vars
    %  TerminalTime = Symbolic var representing final time
    %  ControlVector = [m x 1] Symbolic Vector of Control VarNames
    %  Lagrangian = [1 x 1] Sym function of the State and Control Vars
    %  TerminalCost = [1 x 1] Sym function of terminal cost
    %  TerminalConstraintVector = [p x 1] Sym vector of terminal constraints
    %  DynamicConstraintVector = [o x 1] Sym vector of dynamics f(x, u)
    %  Boundary Conditions = [n x 1] Initial Conditions
    % 
    %  Author: Christian Pedrigal
    %  Last Modified: Mar 21, 2024
    %  Email: cpedrigal@scu.edu
    %  Professor: Mohammad Ayoubi

    
    properties
        % Problem definition (see class help for sizes)
        StateVector
        TerminalStateVector
        ControlVector
        Lagrangian
        TerminalCost
        TerminalConstraintVector
        DynamicConstraintVector
        BoundaryConditions
        TerminalTime
    end

    properties (Access = private)
        % Sizes: n states, m controls, o dynamics, p terminal constraints
        n
        m
        o
        p
    end

    properties (Dependent)
        % Derived symbolically on every access
        Hamiltonian
        TranversalityCondition
        StateEqs
        CostateEqs
        StationaryEqs
        OptimalControlLawCandidates
        LambdaVector
        NuVector
    end
    
    methods
        function thisBasicOCL = BasicOptimalControlLaw(...
                StateVector, ...
                TerminalStateVector, ...
                TerminalTime, ...
                ControlVector, ...
                Lagrangian, ...
                TerminalCost, ...
                TerminalConstraintVector, ...
                DynamicConstraintVector, ...
                BoundaryConditions ...
                )
            % Store the problem and record its dimensions.

            thisBasicOCL.StateVector = StateVector;
            thisBasicOCL.TerminalStateVector = TerminalStateVector;
            thisBasicOCL.TerminalTime = TerminalTime;
            thisBasicOCL.ControlVector = ControlVector;
            thisBasicOCL.Lagrangian = Lagrangian;
            thisBasicOCL.TerminalCost = TerminalCost;
            thisBasicOCL.TerminalConstraintVector = TerminalConstraintVector;
            thisBasicOCL.DynamicConstraintVector = DynamicConstraintVector;
            thisBasicOCL.BoundaryConditions = BoundaryConditions;

            thisBasicOCL.n = thisBasicOCL.getStateVectorLength();
            thisBasicOCL.m = thisBasicOCL.getControlVectorLength();
            thisBasicOCL.o = thisBasicOCL.getDynamicConstraintVectorLength();
            thisBasicOCL.p = thisBasicOCL.getTerminalConstraintVectorLength();

            % thisBasicOCL.formLambdaVector();
            % thisBasicOCL.formNuVector();
          
        end

        function n = getStateVectorLength(theBasicOCL)
            % Number of states n.
            n = length(theBasicOCL.StateVector);
        end

        function m = getControlVectorLength(theBasicOCL)
            % Number of controls m.
            m = length(theBasicOCL.ControlVector);
        end

        function o = getDynamicConstraintVectorLength(theBasicOCL)
            % Number of dynamic constraints o.
            o = length(theBasicOCL.DynamicConstraintVector);
        end

        function p = getTerminalConstraintVectorLength(theBasicOCL)
            % Number of terminal constraints p.
            p = length(theBasicOCL.TerminalConstraintVector);
        end

        function Hamiltonian = get.Hamiltonian(theBasicOCL)
            % H = L + lambda' * f.
            Hamiltonian = theBasicOCL.Lagrangian + ...
                      theBasicOCL.LambdaVector.'*...
                      theBasicOCL.DynamicConstraintVector;
        end

        function CoEqs = get.CostateEqs(theBasicOCL)
            % Costate equations dlambda_i/dt = -dH/dx_i.
            CoEqs = cell(theBasicOCL.n, 1);

            for i = 1:theBasicOCL.n
                CoEqs{i} = -diff(theBasicOCL.Hamiltonian, ...
                    theBasicOCL.StateVector(i));
            end
            CoEqs = sym(CoEqs);

        end

        function StateEqs = get.StateEqs(theBasicOCL)
            % State equations dx_i/dt = dH/dlambda_i (recovers f).
            StateEqs = cell(theBasicOCL.o, 1);

            for i = 1:theBasicOCL.o
                StateEqs{i} = diff(theBasicOCL.Hamiltonian, ...
                    theBasicOCL.LambdaVector(i));
            end
            StateEqs = sym(StateEqs);

        end

        function StationaryEqs = get.StationaryEqs(theBasicOCL)
            % Stationarity conditions dH/du_j (set to 0).
            StationaryEqs = cell(theBasicOCL.m, 1);

            for i = 1:theBasicOCL.m
                StationaryEqs{i} = diff(theBasicOCL.Hamiltonian, ...
                    theBasicOCL.ControlVector(i));
            end

            StationaryEqs = sym(StationaryEqs);

        end

        function u = get.OptimalControlLawCandidates(theBasicOCL)
            % Solve the stationarity conditions for the controls.
            u = solve(theBasicOCL.StationaryEqs, ...
                theBasicOCL.ControlVector);
        end

        function dyn = getOptimalDynamicsVector(theBasicOCL, optimalLaw)
            % Substitute optimalLaw for each control into the dynamics.
            % Returns an [o x m] sym array, one column per control.
            dyn = cell(theBasicOCL.o, theBasicOCL.m);

            for i = 1:theBasicOCL.o
                for j = 1:theBasicOCL.m
                    dyn{i, j} = simplify(...
                        subs(...
                        theBasicOCL.DynamicConstraintVector(i), ...
                        theBasicOCL.ControlVector(j), ...
                        optimalLaw...
                            )...
                        );
                end
            end

            dyn = sym(dyn);

        end

        

        function [TC] = get.TranversalityCondition(theBasicOCL)
            % Transversality conditions (each set to 0):
            %   TC.diffX = dphi/dx(tf) + (dpsi/dx(tf))' * nu - lambda(tf)
            %   TC.diffT = dphi/dtf    + (dpsi/dtf)' * nu    + H(tf)

            PHI_X = cell(theBasicOCL.n, 1);
            PSI_X = cell(theBasicOCL.p, theBasicOCL.n);
            
            PHI_T = diff(theBasicOCL.TerminalCost, theBasicOCL.TerminalTime);
            PSI_T = cell(theBasicOCL.p, 1);
            
            % Populate PHI_X
            for i = 1:theBasicOCL.n
                PHI_X{i} = diff(theBasicOCL.TerminalCost, ...
                    theBasicOCL.TerminalStateVector(i));
            end
            PHI_X = sym(PHI_X); % Conversion to a symbolic array

            % Populate PSI_X
            for i = 1:theBasicOCL.p
                for j = 1:theBasicOCL.n
                    PSI_X{i, j} = diff( ...
                        theBasicOCL.TerminalConstraintVector(i), ...
                        theBasicOCL.TerminalStateVector(j));
                end
            end
            PSI_X = sym(PSI_X); % Conversion to a symbolic array


            % Populate PSI_X
            for i = 1:theBasicOCL.p
                PSI_T{i} = diff(...
                    theBasicOCL.TerminalConstraintVector(i), ...
                    theBasicOCL.TerminalTime);
            end
            PSI_T = sym(PSI_T); % Conversion to a symbolic array

            TC.diffX = PHI_X ...
                + PSI_X.'*theBasicOCL.NuVector ...
                - theBasicOCL.LambdaVector;
            TC.diffT = PHI_T ...
                + PSI_T.'*theBasicOCL.NuVector ...
                + theBasicOCL.Hamiltonian;
           
        end

        function [lambdaVector] = get.LambdaVector(theBasicOCL)
            % Costates Lambda1..Lambda_o.
            lambdaVector = sym('Lambda', [theBasicOCL.o, 1]);
        end

        function [nuVector] = get.NuVector(theBasicOCL)
            % Terminal-constraint multipliers Nu1..Nu_p.
            nuVector = sym('Nu', [theBasicOCL.p 1]);
        end

    end

end
