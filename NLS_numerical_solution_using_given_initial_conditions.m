%numerical solution
omega_0 = 2 * pi;
g = 9.81;
alpha_0 = 0.03;
X = 0:1:20;
%omega = 1;
%omega_1 = 1.2;
omega = [1, 1.2];
T = 0:((4 * pi) / omega(1));
%T = 0:((4 * pi) / omega_1);
%T = 0:((4 * pi) / omega(2));
A = alpha_0 * (1 + 0.1 * cos(omega(1) * T));
A1 = alpha_0 * (1 + 0.1 * cos(omega(2) * T));
h = 0.01;
N = 100;
%t = 0:h:N * h;

for i = 1:N
    A_linear = fft(A);
    %A_nonlinear = A .* exp(-1i * abs(A).^2 * h);
    %A = ifft(A_linear + A_nonlinear);
    A = ifft(A_linear);
end

figure()
plot(T, abs(A).^2);
title("Pulse propagation for omega = 1");
xlabel("Time (s)");
ylabel("Wave Elevation (m)");
grid on

%hold on

for i = 1:N
    A1_linear = fft(A1);
    %A_nonlinear = A .* exp(-1i * abs(A).^2 * h);
    %A = ifft(A_linear + A_nonlinear);
    A1 = ifft(A1_linear);
end

figure()
plot(T, abs(A1).^2);
title("Pulse propagation for omega = 1.2");
xlabel("Time (s)");
ylabel("Wave Elevation (m)");
grid on

%hold off