% Example Client Code of BasicOptimalControlLaw
clear; close all; clc;

% State Vector
syms x y ux uy
stateVector = [x; y; ux; uy];

% Final States and Time
syms t_f x_f y_f ux_f uy_f
TerminalStateVector = [x_f; x_f; ux_f; uy_f];
TerminalTime = t_f;


% Control Vector
syms gamma
controlVector = gamma;

% Lagrangian
Langrangian = 0;

% Dynamic Constraint Vector
syms a gamma v h
DynamicConstraintVector = [ ...
                            ux;
                            uy;
                            a*cos(gamma);
                            a*sin(gamma);
                            % v
                            ];

% Terminal Constraint Vector
TerminalConstraintVector = [ ...
                            x_f - (x - v*t_f);
                            y_f - h
                            ];

% Terminal Cost Function
TerminalCost = t_f;

% Boundary COnditions
syms x_0 y_0 ux_0 uy_0 xp_0 yp_0
BC = [ ...
        x_0 - 0;
        x_0 - 0;
        ux_0 - 0;
        uy_0 - 0;
        xp_0 - 0;
        yp_0 - 0;
      ];

% Instantation of Class
MinimumTime = BasicOptimalControlLaw(...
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
Hamiltonian = MinimumTime.Hamiltonian()

CostateEqs = MinimumTime.CostateEqs()

StateEqs = MinimumTime.StateEqs()

StationaryEqs = MinimumTime.StationaryEqs()

TC = MinimumTime.TranversalityCondition();
TC.diffX
TC.diffT

% Get Optimal Control Law
OCLawCandidates = MinimumTime.OptimalControlLawCandidates()

% Apply Optimal Control Law to Obtain Optimal State Trajectory
OptimalTraj = MinimumTime.getOptimalDynamicsVector(...
                                                OCLawCandidates(1))






