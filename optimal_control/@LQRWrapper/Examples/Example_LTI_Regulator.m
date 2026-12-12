% Example LQRWrapper Class - LTI Regulator
close all; clear; clc;

% Creation of t
syms t

% Inputs

A = [0, 1; % State Matrix
    -2, -3];

B = [0; % Input Matrix
    1];

Q = [0.4, 0; % State-Cost Matrix
     0, 0];

R = 0.01; % Input-Cost Matrix

r = [0; 0]; % Reference Vector

X0 = [1; 2]; % Initial States

S_f = zeros(size(A)); % Terminal State Cost Matrix

tspan = 0:0.1:30; % Time span

% Creation of LQRWrapper Instance
LTI_Regulator = LQRWrapper(A, B, Q, R, S_f, tspan, r, X0);

% Get Symbolic dSdt and dGdt
dSdt = LTI_Regulator.dSdt()
dGdt = LTI_Regulator.dGdt()

% Get S and G history
history.S = LTI_Regulator.historyS();
history.G = LTI_Regulator.historyG();


% Return indices of lower Triangle + Diagonals of Matrix
ind = GetIndicesOfSymmetricMatrix(width(dSdt));

% Get Kalman Gains over time
KalmainGainSymbolic = LTI_Regulator.getKalmanGainSymbolic()
history.Gains = LTI_Regulator.getKalmanHistory();
GainsLTI = LTI_Regulator.getLTIKalmanGains()

% Plot states over time
[States, Control] = LTI_Regulator.historyStates();

% Flatten 3D matrices
flattenS = LTI_Regulator.flatten3DMatrixOverTime(history.S);
flattenG = LTI_Regulator.flatten3DMatrixOverTime(history.G);
flattenGains = LTI_Regulator.flatten3DMatrixOverTime(history.Gains);
flattenStates = LTI_Regulator.flatten3DMatrixOverTime(States);
flattenControl = LTI_Regulator.flatten3DMatrixOverTime(Control);


% Plot S Matrix
figure(1); hold on;
for i = ind  
    plot(LTI_Regulator.timeSpan, flattenS(:, i), "LineWidth", 2);
end
grid on;
legend(["$$S_{11}$$", "$$S_{21}$$", "$$S_{22}$$"], "Interpreter","latex");
xlabel("Time [s], (t)"); ylabel("S");
title("S Matrix over time");
hold off;

% Plot G Matrix
figure(2); hold on;
for i = 1:width(flattenG)
    plot(LTI_Regulator.timeSpan, flattenG(:, i), "LineWidth", 2);
end
grid on;
legend(["$$G_1$$", "$$G_2$$"], "Interpreter","latex");
xlabel("Time [s], (t)"), ylabel("G");
title("G Matrix over time");
hold off;

% Plot Gains
figure(3); hold on;
for i = 1:width(history.Gains)
    plot(LTI_Regulator.timeSpan, flattenGains(:, i), "LineWidth", 2);
end
xlabel("Time [s], (t)"), ylabel("Gains");
title("Gains over time")
grid on; hold off;

% Plot States
figure(4); hold on;
for i=1:height(States)
    plot(LTI_Regulator.timeSpan, flattenStates(:, i), "--", "LineWidth", 2);
end
fplot(r, [LTI_Regulator.begTime, LTI_Regulator.finalTime], "LineWidth", 2);
xlabel("Time [s], (t)"), ylabel("States");
legend(["$$x_1(t)$$", "$$x_2(t)$$", "$$r_1(t)$$", "$$r_2(t)$$"],...
                                                    "Interpreter","latex");
title("States over time")
grid on; hold off;

% Plot Control
figure(5); hold on;
for i = 1:width(Control)
    plot(LTI_Regulator.timeSpan, flattenControl(:, i), "LineWidth", 2);
end
xlabel("Time [s], (t)"), ylabel("Control u(t)");
title("Control over time")
grid on; hold off;



