classdef LQRWrapper
    %LQRWRAPPER Finite-horizon LQR regulator and tracker (LTI or LTV).
    %   Solves the finite-horizon linear-quadratic problem
    %     minimize  1/2 e(tf)' S_f e(tf) + 1/2 int( e' Q e + u' R u ) dt,
    %     e = x - r,  dx/dt = A(t) x + B(t) u
    %   with the sweep method: the Riccati equation for S(t) (and, when
    %   tracking, the linear equation for G(t)) is integrated backward
    %   from tf with ode45. The closed loop is then simulated forward with
    %   Euler steps on the timeSpan grid using u = -K x (+ the G feedforward).
    %
    %   A and B may be numeric (LTI) or symbolic functions of t (LTV).
    %   A non-zero referenceVector r makes it a tracking problem.
    %
    %   Usage:
    %     syms t
    %     lqr = LQRWrapper(A, B, Q, R, S_f, linspace(0, 10, 1001), [0; 0], x0);
    %     K = lqr.getLTIKalmanGains();        % constant gain (LTI only)
    %     [x, u] = lqr.historyStates();       % 3D arrays: [n x 1 x time]
    %
    %   See Examples/ for LTI/LTV regulator and tracking cases and a
    %   cooperative adaptive cruise control (CACC) platoon.
    %
    %   Note: getKalman* return the LQR feedback gain K = R^-1 B' S (not a
    %   Kalman filter gain); the name is historical.
    
    properties
        
        % Matrices
        A
        B
        Q
        R
        S_f
        
        % Boolean values
        isLTI
        isTracking

        % Time Values
        timeSpan

        % Boundary conditions
        x_init
        
        % Reference Vector
        referenceVector
    end

    properties (Dependent)
        S
        G
        G_f
        dSdt
        dGdt   
        finalTime
        timeStep
        timeLength
        begTime
        historyS
        historyG
    end

    properties (Dependent, Access = private)

    end

    properties (Access = private)
        isALTI
        isBLTI
        RE = 'No Reference vector';
        numStates
        numInputs
        historySG
        historyA
        historyB
    end
  

    methods

        function obj = LQRWrapper(A, B, Q, R, S_f, timeSpan, referenceVector, ...
                                                                    x_init)
            % Construct the problem, validate sizes, and solve the
            % Riccati equations over timeSpan.
            %
            % param A, B: state and input matrices (numeric or sym in t)
            % param Q, R: state and input weights
            % param S_f: terminal state weight
            % param timeSpan: evenly spaced time grid [t0 ... tf]
            % param referenceVector: [n x 1] reference (zeros = regulator)
            % param x_init: [n x 1] initial state
            obj.A = A;
            obj.B = B;
            obj.Q = Q;
            obj.R = R;
            obj.S_f = S_f;
            obj.timeSpan = timeSpan;
            obj.referenceVector = referenceVector;
            obj.x_init = x_init;

            % Check if LTI
            obj.isLTI = (obj.checkIfLTI(obj.A) && obj.checkIfLTI(obj.B));

            % Check if Tracking 
            obj.isTracking = obj.checkIfTracking();

            % Store number of States
            obj.numStates = width(A);
            obj.numInputs = width(B);

            % Catch any Invalid Inputs
            obj.isSquare(obj.A);
            obj.isSquare(obj.Q);
            obj.isSquare(obj.R);
            obj.isSquare(obj.S_f);
            
            % Validate sizes of the inputs
            obj.validateLength(obj.B, obj.numStates);
            obj.validateLength(obj.B', obj.numInputs);
            obj.validateLength(obj.Q, obj.numStates);

            obj.validateLength(obj.R, obj.numInputs);
            obj.validateLength(obj.R', obj.numInputs);

            obj.validateLength(obj.referenceVector, obj.numStates);
            obj.isSquare(obj.S_f);

            % Save historySG (Cannot save as dependent method, since it's
            % computationally expensive)
            obj.historySG = obj.getHistorySG();
            obj.historyA = obj.getHistoryA();
            obj.historyB = obj.getHistoryB();


        end
       

        function bool = checkIfLTI(self, arg)
            % Check if given argument is a symbolic function of time

            % param arg: argument to check if it is a symbolic function
            % return bool: boolean value if the argument is symbolic

            if (isa(arg, 'sym'))
                bool = false;
            else
                bool = true;
            end

        end

        function bool = checkIfTracking(self)
            % Check is the class is a LQR Tracking Problem

            if all(self.referenceVector == 0)
                bool = false; % Not tracking since reference is non-zero
            else
                bool = true; % Tracking since reference is zero
            end

        end

        function S = get.S(self)
            % Get symbolic S matrix (from the Sweep Method)

            S = sym('S', [self.numStates, self.numStates]);

        end

        function G = get.G(self)
            % Get symbolic G matrix (from the Tracking version of Sweep
            % method)
            
            G = sym('G', [self.numStates, 1]);
        
        end

        function K = getKalmanGainSymbolic(self)
            % Return symbolic form of Kalman Gains

            K = (self.R)^-1*(self.B).'*self.S;

        end

        function Gains = getLTIKalmanGains(self)
            % Return Constant Values of K if if the system is LTI
            if (self.isLTI)
                [K, ~] = getKalmanHistory(self);
                Gains = K(:, :, 1);

            else
                disp("System is LTV. Kalman Gains are not constant.")
                Gains = [];
            end
        end

        function [K, Kg] = getKalmanHistory(self)
            % Return 3D array (matrix over time) of Kalman Gains and the
            % augmented Kalman gains for the reference vector
            %
            % return K: Kalman Gains
            % return Kg: Kalman Gains for the reference vector (non-zero 
            % for Tracking problems)
            
            K = zeros([size(self.getKalmanGainSymbolic), self.timeLength]);
            Kg = zeros([size((self.R^-1)*self.B'*self.G), self.timeLength]);
            
            tmp_B = self.historyB;
            for i = 1:self.timeLength
                K(:, :, i) = (self.R^-1)*(tmp_B(:,:,i)).'*self.historyS(:, :, i);

                Kg(:, :, i) = -(self.R^-1)*(tmp_B(:,:,i)).'*self.historyG(:, :, i);
            end

        end

        function [x_out, u_out] = historyStates(self)
            % Returns 3D array (matrix over time) of time history of the
            % system states and the controls
            %
            % return x_out: 3D array of time history of states
            % return u_out: 3D array of time history of controls

            x_out = zeros(self.timeLength, self.numStates);
            u_out = zeros(self.timeLength, self.numInputs);
            
            X = self.x_init;

            [K, Kg] = getKalmanHistory(self);

            for i = 1:self.timeLength
                 
                [dx, U] = self.dXdt(...
                            X, ...
                            self.historyA(:, :, i), ...
                            self.historyB(:, :, i), ...
                            K(:, :, i), ...
                            Kg(:, :, i)...
                            );
                X = X + self.timeStep * dx;

                x_out(i, :) = X';
                u_out(i, :) = U';

            end

            x_out = self.reshapeTo3DMatrixOverTime(x_out, [self.numStates, 1]);
            u_out = self.reshapeTo3DMatrixOverTime(u_out, [self.numInputs, 1]);

        end
             

        function dSdt = get.dSdt(self)
            % Get time derivative of S matrix

            dSdt = collect(-self.S*self.A - self.A.'*self.S - self.Q ...
             + simplify(expand(self.S*self.B*(self.R^-1)*self.B.'*self.S)));

        end

        function dGdt = get.dGdt(self)
            % Get time derivative of G matrix
            
            dGdt = -(self.A.' - self.S*self.B*(self.R^-1)*self.B.')*self.G...
                        + self.Q*self.referenceVector; 
          
        end

        function G_f = get.G_f(self)
            % Get final value of G matrix (applies only for Tracking
            % problems)
            
            if (self.isTracking)
                func_ref_vector = matlabFunction(self.referenceVector);
                G_f = -self.S_f*func_ref_vector(self.finalTime);
            else
                G_f = -self.S_f*self.referenceVector;
            end


        end

        function historyS = get.historyS(self)
            % Get 3D array (matrix over time) of S matrix
            
             historyS = self.reshapeTo3DMatrixOverTime(...
                                self.historySG(:, 1:self.numStates^2), ...
                                size(self.S) ...
                                );

        end

        function historyG = get.historyG(self)
            % Get 3D array (matrix over time) of G matrix
            
            historyG = self.reshapeTo3DMatrixOverTime(...
                        self.historySG(:, self.numStates^2 + 1:end), ...
                        size(self.G)...
                        );

        end

        function historyA = getHistoryA(self)
            % Get 3D array (matrix over time) of A matrix 
            % if A is LTI, then it will be A over timeSpan

            historyA = self.evalTimeHistory(self.A);

        end

        function historyB = getHistoryB(self)
            % Get 3D array (matrix over time) of B matrix 
            % if B is LTI, then it will be B over timeSpan

            historyB = self.evalTimeHistory(self.B);

        end

        function begTime = get.begTime(self)
            % Get initial time

            begTime = self.timeSpan(1);
        end
        
        function finalTime = get.finalTime(self)
            % Get final time
            
            finalTime = self.timeSpan(end);

        end

        function ts = get.timeStep(self)
            % Get unit time

            ts = (self.finalTime - self.begTime ) ...
                                                   / (self.timeLength - 1);
        end

        function tl = get.timeLength(self)
            % Get number of time steps
            tl = length(self.timeSpan);
        end

        function m = reshapeTo3DMatrixOverTime(self, flattenedArray, size)
            % Reshapes a flattened array to a 3D array (matrix over time)
            %
            % param flattenedArray: Flatten array that has an assumed
            % length of timeSpan, and the width of the matrix values
            % param size: array of two elements, the width and length of
            % the matrix. Must equal the width of the flattened Array
            % return m: 3D array whose length is equal to timeSpan

            if (width(flattenedArray) ~= size(1)*size(2))
              FE = MException('LQRWrapper:reshapeTo3DMatrixOverTime:InvalidInput', ...
                     'size must equal width of flattenedArray');
               throw(FE)
            end

            m = zeros([size, self.timeLength]);

            for i = 1:self.timeLength
                m(:,:,i) = reshape(flattenedArray(i, :), [size, 1]);
            end
        end

        function t = flatten3DMatrixOverTime(self, Matrix3D)
            % Flattens a 3D array to a 2D matrix whose length is the third
            % dimension (usually time)
            %
            % param matrix3D: 3D array
            % return t: 2D array flattend from 3D whose length is timeSpan
            
            t = zeros(self.timeLength, height(Matrix3D)*width(Matrix3D) );
                
            for i = 1:self.timeLength
                t(i, :) = reshape(Matrix3D(:, :, i), ...
                                [1, height(Matrix3D)*width(Matrix3D)]);
            end

        end

        function historySG = getHistorySG(self)
            % Solves S and G from dSGdt (dSdt and dGdt) 
            
            % Put symbolic variables into a single array
            SG_vars = [symvar(self.S).'; symvar(self.G).'];

            % Put ricatti equations into a single array
            dSGdt = [reshape(self.dSdt, [], 1); self.dGdt];

            % Convert S1_1 to s(1), S2_1 to s(2), etc..
            for i = 1:length(SG_vars)
                dSGdt = subs(dSGdt, SG_vars(i), str2sym(strcat('s(',num2str(i),')')));
            end
            
            % Convert to Matlab Function to be solved by ode45
            dSGdt = matlabFunction(dSGdt, 'Vars', {'t', 's'});
            
            % Get final conditions
            SG_f = [reshape(self.S_f, [], 1); self.G_f];

            % Use ODE45 solver to get history
            options = odeset('RelTol',1e-14,'AbsTol',1e-14);
            [~, historySG] = ode45(dSGdt, flip(self.timeSpan), SG_f, options);

            historySG = flipud(historySG);
            
        end

    end

    methods (Access = private)

        function history = evalTimeHistory(self, matrix)
            % Evalutes a matrix over timeSpan. If the matrix is symbolic
            % function of time `t`, then the values time history will be
            % evaluated. If the matrix contains only double values, then it
            % will effectively convert it to a 3D matrix of double values.
            %
            % param matrix: Any matrix, especially those that are a
            % symbolic functions of `t`
            % return history: 3D matrix of time history of the matrix

            sizeMatrix = size(matrix);
            
            % Turn A into a 3D Matrix over time
            history = zeros([sizeMatrix, self.timeLength]);
            for i = 1:self.timeLength 
                if self.checkIfLTI(matrix)
                    history(:, :, i) = matrix;
                else
                    % Convert symbolic A into a function_handle over time
                    tmp_func = matlabFunction(matrix);
                    history(:, :, i) = tmp_func(self.timeSpan(i));
                end
            end

        end

        function bool = isSquare(self, arg)
            % Checks if arg is square

            bool = (length(arg) == width(arg));

            if bool == false
               ME = MException('%s is not square', arg);
               throw(ME)
            end

        end

        function bool = validateLength(self, arg, desiredLength)
            % Checks if the height of arg is equal to desiredLength

            bool = (height(arg) == desiredLength);

            if bool == false
               ME = MException('LQRWrapper:validateLength:InvalidInput', ...
                                        'Must be %s', desiredLength);
               throw(ME)

            end

        end

        function el = getIndicesOfSymmetricMatrix(self, arg)
            % Returns the indices of a symmetric matrix
            
            el = unique(tril(reshape(1:arg^2, [arg arg])));
            el = el(2:end);
            
        end

        function [dx, u] = dXdt(self, x, A, B, K, G)
            % Closed Loop feedback form of the State Space

            u = -K*x;
            dx = (A - B*K)*x  + B*G;
        end


    end


end
