% Example Client Code of BasicOptimalControlLaw
clear; close all; clc;

% State Vector
syms x1 x2
stateVector = [x1; x2];

% Final States and Time
syms tf x1_f x2_f
TerminalStateVector = [x1_f; x2_f];
TerminalTime = tf;


% Control Vector
syms theta
controlVector = theta;

% Lagrangian
Langrangian = 0;

% Dynamic Constraint Vector
syms v w
DynamicConstraintVector = [ ...
                            v*cos(theta);
                            v*sin(theta) + w
                            ];

% Terminal Constraint Vector
syms x1_f x2_f
TerminalConstraintVector = [ ...
                            x1_f - tf;
                            x2_f - tf
                            ];

% Terminal Cost Function
TerminalCost = tf;

% Boundary COnditions
syms x1_0 x2_0
BC = [ ...
        x1_0 - 0;
        x2_0 - 0
      ];

% Instantation of Class
SimpleZermolosProblem = BasicOptimalControlLaw(...
    stateVector, ...
    TerminalStateVector, ...
    TerminalTime, ...
    controlVector, ...
    Langrangian, ...
    TerminalCost,...
    TerminalConstraintVector, ...
    DynamicConstraintVector, ...
    BC ...
    );

% Get Hamiltonian, Euler-Lagrange Equations, Tranversality Conditions
Hamiltonian = SimpleZermolosProblem.Hamiltonian()

CostateEqs = SimpleZermolosProblem.CostateEqs()

StateEqs = SimpleZermolosProblem.StateEqs()

StationaryEqs = SimpleZermolosProblem.StationaryEqs()

TC = SimpleZermolosProblem.TranversalityCondition();
TC.diffX
TC.diffT

% Get Optimal Control Law
OCLawCandidates = SimpleZermolosProblem.OptimalControlLawCandidates()

% Apply Optimal Control Law to Obtain Optimal State Trajectory
OptimalTraj = SimpleZermolosProblem.getOptimalDynamicsVector(...
                                                OCLawCandidates(1))






