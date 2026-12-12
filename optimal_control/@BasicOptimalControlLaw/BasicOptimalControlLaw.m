classdef BasicOptimalControlLaw
    % BasicOptimalControlLaw Symbolic Solver of Simple OC Problems
    %  StateVector = [n x 1] Symbolic Vector of State VarNames
    %  TerminalStateVector = [n x 1] Symbolic Vector of Terminal State Vars
    %  TerminalTime = Symbolic var representing final time
    %  ControlVector = [m x 1] Symbolic Vector of Control VarNames
    %  Lagrangian = [1 x 1] Sym function of the State and Control Vars
    %  TerminalCost = [1 x 1] Sym function of terminal cost
    %  TerminalCostVector = [o x 1] Sym vector of terminal constraints
    %  DynamicConstraintVector = [p x 1] Sym vector of dynamic constraints
    %  Boundary Conditions = [n x 1] Initial Conditions
    % 
    %  Author: Christian Pedrigal
    %  Last Modified: Mar 21, 2024
    %  Email: cpedrigal@scu.edu
    %  Professor: Mohammad Ayoubi

    
    properties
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
        n
        m
        o
        p
    end

    properties (Dependent)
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
            n = length(theBasicOCL.StateVector);
        end

        function m = getControlVectorLength(theBasicOCL)
            m = length(theBasicOCL.ControlVector);
        end

        function o = getDynamicConstraintVectorLength(theBasicOCL)
            o = length(theBasicOCL.DynamicConstraintVector);
        end

        function p = getTerminalConstraintVectorLength(theBasicOCL)
            p = length(theBasicOCL.TerminalConstraintVector);
        end

        function Hamiltonian = get.Hamiltonian(theBasicOCL)
            Hamiltonian = theBasicOCL.Lagrangian + ...
                      theBasicOCL.LambdaVector.'*...
                      theBasicOCL.DynamicConstraintVector;
        end

        function CoEqs = get.CostateEqs(theBasicOCL)
            CoEqs = cell(theBasicOCL.n, 1);

            for i = 1:theBasicOCL.n
                CoEqs{i} = -diff(theBasicOCL.Hamiltonian, ...
                    theBasicOCL.StateVector(i));
            end
            CoEqs = sym(CoEqs);

        end

        function StateEqs = get.StateEqs(theBasicOCL)
            StateEqs = cell(theBasicOCL.o, 1);

            for i = 1:theBasicOCL.o
                StateEqs{i} = diff(theBasicOCL.Hamiltonian, ...
                    theBasicOCL.LambdaVector(i));
            end
            StateEqs = sym(StateEqs);

        end

        function StationaryEqs = get.StationaryEqs(theBasicOCL)
            StationaryEqs = cell(theBasicOCL.m, 1);

            for i = 1:theBasicOCL.m
                StationaryEqs{i} = diff(theBasicOCL.Hamiltonian, ...
                    theBasicOCL.ControlVector(i));
            end

            StationaryEqs = sym(StationaryEqs);

        end

        function u = get.OptimalControlLawCandidates(theBasicOCL)
            u = solve(theBasicOCL.StationaryEqs, ...
                theBasicOCL.ControlVector);
        end

        function dyn = getOptimalDynamicsVector(theBasicOCL, optimalLaw)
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
            lambdaVector = sym('Lambda', [theBasicOCL.o, 1]);
        end

        function [nuVector] = get.NuVector(theBasicOCL)
            nuVector = sym('Nu', [theBasicOCL.p 1]);
        end

    end

end
