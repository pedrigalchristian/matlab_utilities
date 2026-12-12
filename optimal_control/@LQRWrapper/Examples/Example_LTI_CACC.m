% Example LQRWrapper Class for CACC variables - LTI Regulator
% Example: for 3 Cars
close all; clear; clc;

% Creation of t
syms t

% System Parameters
h_des = 20; % m
v_des = 15; % m/s

global v_max;
global h_s; 
global h_g;
v_max = 30; % m/s
h_s = 5; % m
h_g = 35; % m

% Parameters per vehicle
a1 = 0.10; 
a2 = 0.15;
a3 = 0.20;

b1 = 0.35;
b2 = 0.25;
b3 = 0.15;

h1 = 0;
h2 = 35;
h3 = 10;


A = [C(a1, b1, h1), zeros(2), zeros(2);
     P(b1), C(a2, b2, h2), zeros(2);
     zeros(2), P(b2), C(a3, b3, h3)];

B = [0, 0, 0, 0, 0, 1]';

Q = diag([100, 0.1, 1, 50, 1, 0.1]);

R = 0.5; % Input-Cost Matrix

r = zeros(6, 1);
% r = [h_des + 0*t, v_des, h_des, v_des, h_des, v_des].'; % Reference Vector

X0 = [h1, 0, h2, 0, h3, 0]'; % Initial States

S_f = zeros(size(A)); % Terminal State Cost Matrix

tspan = 0:0.1:30; % Time span
% Creation of LQRWrapper Instance
LTI_Tracking = LQRWrapper(A, B, Q, R, S_f, tspan, r, X0);

% Get Symbolic dSdt and dGdt
dSdt = LTI_Tracking.dSdt()
dGdt = LTI_Tracking.dGdt()

% Get S and G history
history.S = LTI_Tracking.historyS();
history.G = LTI_Tracking.historyG();


% Return indices of lower Triangle + Diagonals of Matrix
ind = GetIndicesOfSymmetricMatrix(width(dSdt));

% Get Kalman Gains over time
KalmainGainSymbolic = LTI_Tracking.getKalmanGainSymbolic()
history.Gains = LTI_Tracking.getKalmanHistory();
GainsLTI = LTI_Tracking.getLTIKalmanGains()

% Plot states over time
[States, Control] = LTI_Tracking.historyStates();

% Flatten 3D matrices
flattenS = LTI_Tracking.flatten3DMatrixOverTime(history.S);
flattenG = LTI_Tracking.flatten3DMatrixOverTime(history.G);
flattenGains = LTI_Tracking.flatten3DMatrixOverTime(history.Gains);
flattenStates = LTI_Tracking.flatten3DMatrixOverTime(States);
flattenControl = LTI_Tracking.flatten3DMatrixOverTime(Control);


% Plot S Matrix
figure(1); hold on;
for i = ind  
    plot(LTI_Tracking.timeSpan, flattenS(:, i), "LineWidth", 2);
end
grid on;
legend(["$$S_{11}$$", "$$S_{21}$$", "$$S_{22}$$"], "Interpreter","latex");
xlabel("Time [s], (t)"); ylabel("S");
title("S Matrix over time");
hold off;

% Plot G Matrix
figure(2); hold on;
for i = 1:width(flattenG)
    plot(LTI_Tracking.timeSpan, flattenG(:, i), "LineWidth", 2);
end
grid on;
legend(["$$G_1$$", "$$G_2$$"], "Interpreter","latex");
xlabel("Time [s], (t)"), ylabel("G");
title("G Matrix over time");
hold off;

% Plot Gains
figure(3); hold on;
for i = 1:width(history.Gains)
    plot(LTI_Tracking.timeSpan, flattenGains(:, i), "LineWidth", 2);
end
xlabel("Time [s], (t)"), ylabel("Gains");
title("Gains over time")
grid on; hold off;

% Plot States
figure(4); hold on;
for i=1:height(States)
    plot(LTI_Tracking.timeSpan, flattenStates(:, i), "--", "LineWidth", 2);
end
%fplot(r, [LTI_Tracking.begTime, LTI_Tracking.finalTime], "LineWidth", 2);
xlabel("Time [s], (t)"), ylabel("Distance (m)");
legend(["$$x_1(t)$$", "$$x_2(t)$$", "$$x_3(t)$$", "$$x_4(t)$$", ...
    "$$x_5(t)$$", "$$x_5(t)$$"],...
                            "Interpreter","latex");
title("States over time")
yyaxis right
ylabel("Speed (m/s)")
grid on; hold off;

% Plot Control
figure(5); hold on;
for i = 1:width(Control)
    plot(LTI_Tracking.timeSpan, flattenControl(:, i), "LineWidth", 2);
end
xlabel("Time [s], (t)"), ylabel("Control u(t)");
title("Control over time")
grid on; hold off;

% Functions
function out = C(alpha, beta, h)

    tau_out = tau(h);

    out = [0, -1; 
          alpha*tau_out, -(beta + alpha*tau_out)];


end

function out = P(beta)

    out = [0, 1; 0, beta];

end

function out = tau(h)
    global h_s
    global h_g
    global v_max
    
    if h < h_s
       h_tmp = 0;
    elseif h > h_g

        h_tmp = v_max ;

    else

        h_tmp = v_max*0.5/(h_s - h_g)*sin(pi*((h_s - h)/(h_s - h_g)));

    end

    out = h_tmp;


end



