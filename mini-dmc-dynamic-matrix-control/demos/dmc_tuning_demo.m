% dmc_tuning_demo.m - DMC Tuning Demonstration (MATLAB/Octave compatible)
%
% Demonstrates the effect of lambda, P, and M on DMC performance.
% This can be run in GNU Octave.

% Step response model: FOPDT
Kp = 2.0; tau = 10; theta = 3; Ts = 1;
N = 60;
s = zeros(N,1);
for k = 1:N
    t = k * Ts;
    if t <= theta
        s(k) = 0;
    else
        s(k) = Kp * (1 - exp(-(t-theta)/tau));
    end
end

% Build dynamic matrix
P = 50; M = 5;
A = zeros(P, M);
for i = 1:P
    for j = 1:M
        if i >= j
            A(i,j) = s(i-j+1);
        end
    end
end

% Unconstrained DMC gain for various lambda
lambdas = [0.01, 0.1, 0.5, 1.0, 5.0];
figure;
hold on;
for li = 1:length(lambdas)
    lam = lambdas(li);
    H = A'*A + lam*eye(M);
    K_row = H \ A';
    K = K_row(1,:);
    plot(1:P, K, 'LineWidth', 1.5);
end
xlabel('Prediction step i');
ylabel('DMC gain K_i');
legend('\lambda=0.01','\lambda=0.1','\lambda=0.5','\lambda=1','\lambda=5');
title('DMC Gain Vector vs. Move Suppression');
grid on;
