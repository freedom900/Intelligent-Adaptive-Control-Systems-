t = [0 6];
y0 = [0;0;0;0];

%% System calculation
options = odeset('OutputFcn', @odeplot);
[t ,y] = ode45(@(t,y) system_eq(t,y), t, y0, options);

% Extract results
theta1 = y(:, 1);
dot_theta1 = y(:, 2);
theta2 = y(:, 3);
dot_theta2 = y(:, 4);

%% Plot Results
% Desired trajectories
thd1 = @(t) pi * sin(2 * pi * t) / 4;
thd2 = @(t) pi * sin(pi * t) / 4;

figure;
subplot(2, 1, 1);
plot(t, theta1, 'b', t, thd1(t), 'r--');
xlabel('Time (s)'); ylabel('θ_1 and θ_{d1} (rad)');
legend('Theta 1', 'Desired Theta 1');
title('Γωνία εκκρεμούς 1');

subplot(2, 1, 2);
plot(t, theta2, 'b', t, thd2(t), 'r--');
xlabel('Time (s)'); ylabel('θ_2 and θ_{d2} (rad)');
legend('Theta 2', 'Desired Theta 2');
title('Γωνία εκκρεμούς 2');

% Retrieve control inputs
u_values = evalin('base', 'u_values');
time = u_values(:, 1);
u1 = u_values(:, 2);
u2 = u_values(:, 3);

% Plot control inputs
figure;
subplot(2, 1, 1);
plot(time, u1, 'b');
xlabel('Time (s)');
ylabel('u_1');
title('Control Input for Pendulum 1');

subplot(2, 1, 2);
plot(time, u2, 'r');
xlabel('Time (s)');
ylabel('u_2');
title('Control Input for Pendulum 2');

    %% System function calculations
    function dydt = system_eq(t, y)
        %% Parameters
        J1 = 0.5;
        J2 = 0.625;
        m1 = 2;
        m2 = 2.5;
        r = 0.5;
        d = 0.5;
        l = 0.5;
        k_spring = 150;
        b = 1;
        g = 9.81;
        s0 = 1;
        s1 = 1;
        s2 = 1;
        theta_s_dot = 0.1;
        T_s = 2;
        T_c = 1;
        
        % Other variables needed for calculations
        G = diag([0.1, 0.1]);   % Adaptation gain matrix
        lambda = 1;             % Stabilization constant
        k = 60;                 % Feedback gain
        dt = 0.01;

        % Centers and widths for phi
        N = 2;
        centers = linspace(-1, 1, N);
        widths = 0.5 * ones(1, N);

        persistent u_values; % Persistent storage for control inputs
        if isempty(u_values)
            u_values = []; % Initialize as empty array
        end
        
        % State variables
        theta1 = y(1); 
        dot_theta1 = y(2);
        theta2 = y(3); 
        dot_theta2 = y(4);
        
        %% Functions
        % Set up and calulate the distance x
        syms sym_theta1 sym_theta2
        x_sym = sqrt(d^2 + d * r * (sin(sym_theta1) - sin(sym_theta2)) + r^2 * (1 - cos(sym_theta2 - sym_theta1)) / 2);
        x = sqrt(d^2 + d * r * (sin(theta1) - sin(theta2)) + r^2 * (1 - cos(theta2 - theta1)) / 2);
        x_dot1 = diff(x_sym, sym_theta1);
        x_dot2 = diff(x_sym, sym_theta2);
        x_dot1 = matlabFunction(x_dot1, 'Vars', [sym_theta1, sym_theta2]);
        x_dot2 = matlabFunction(x_dot2, 'Vars', [sym_theta1, sym_theta2]);

        % Calculate derivatives using the numerical values
        x_dot1_val = x_dot1(theta1, theta2);
        x_dot2_val = x_dot2(theta1, theta2);
        x_dot = sqrt(x_dot1_val^2 + x_dot2_val^2); % Norm of x_dot
        
        % Spring and damper equation
        F = k_spring * (x - l) + b * x_dot;
        
        % Calculate theta
        theta = atan((r/2)*(cos(theta2) - cos(theta1))/(d + (r/2) * (sin(theta1) - sin(theta2))));
        
        % Set up and calculate the frictions, using Taylor series we simplified them   
        tau1 = sign(dot_theta1) * (theta_s_dot * T_c + (T_s - T_c) * (theta_s_dot - abs(dot_theta1))) / theta_s_dot;
        tau2 = sign(dot_theta2) * (theta_s_dot * T_c + (T_s - T_c) * (theta_s_dot - abs(dot_theta2))) / theta_s_dot;
        
        % tau_dot1 = dot_theta1 * (1 - s0);
        % tau_dot2 = dot_theta2 * (1 - s0);

        T1 = s0 * tau1 + dot_theta1 * (s1 * (1 - s0) + s2);
        T2 = s0 * tau2 + dot_theta2 * (s1 * (1 - s0) + s2);

        % Using the Brunovsky method we solve the system of equations
        f1 = (m1 * g * r * sin(theta1) - 0.5 * F * r * cos(theta1-theta) - T1) / J1;
        f2 = (m2 * g * r * sin(theta2) + 0.5 * F * r * cos(theta2-theta) - T2) / J2;
        g1 = 1 / J1;
        g2 = 1 / J2;
        
        % Desired trajectories
        thd1 = @(t) pi * sin(2 * pi * t) / 4;
        thd2 = @(t) pi * sin(pi * t) / 4;
        
        thd1_dot = @(t) (pi^2 / 2) * cos(2 * pi * t);
        thd2_dot = @(t) (pi^2 / 4) * cos(pi * t);
        
        thd1_dot_dot = @(t) -(2 * pi^3 / 4) * sin(2 * pi * t);
        thd2_dot_dot = @(t) -(pi^3 / 4) * sin(pi * t);
    
        % Other equations
        e1 = theta1 - thd1(t);
        e2 = theta2 - thd2(t);
        e1_dot = dot_theta1 - thd1_dot(t);
        e2_dot = dot_theta2 - thd2_dot(t);
        E1 = e1_dot + lambda * e1;
        E2 = e2_dot + lambda * e2;
        
        % Compute phi_f
        x = [e1; e1_dot; e2; e2_dot];
        phi_f = compute_phi_f(x, centers, widths);

        % Neural Network equations
        thf1 = 0;
        thf2 = 0;
        thhatdot1 = -E1 * G * phi_f;
        thhatdot2 = -E2 * G * phi_f;
        thf1 = thf1 + thhatdot1 * dt;
        thf2 = thf2 + thhatdot2 * dt; 
        fhat1 = thf1' * phi_f;
        fhat2 = thf2' * phi_f;
    
        % Control system
        v1 = - thd1_dot_dot(t) + lambda * e1_dot;
        v2 = - thd2_dot_dot(t) + lambda * e2_dot;
        u1 = - fhat1 - v1 - k * E1;
        u2 = - fhat2 - v2 - k * E2;

        % Save u1 and u2
        u_values = [u_values; t, u1, u2];
        
        % Real values (derivatives)
        dydt = zeros(4,1);
        dydt(1) = dot_theta1;
        dydt(2) = f1 + g1 * u1;
        dydt(3) = dot_theta2;
        dydt(4) = f2 + g2 * u2;
    
        % Save u_values for later retrieval
        assignin('base', 'u_values', u_values); % Save u_values in workspace
    end

%% Calculate phi
function phi_f = compute_phi_f(x, centers, widths)
    % Compute Gaussian radial basis functions
    N = length(centers); % Number of basis functions
    phi_f = zeros(N, 1);
    for i = 1:N
        phi_f(i) = exp(-norm(x - centers(i))^2 / (2 * widths(i)^2));
    end
end
