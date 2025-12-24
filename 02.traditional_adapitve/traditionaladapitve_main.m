clear;
clf;
clc;
close all;

%% ÂÆ???äÂÖ¨?î®ËÆäÊï∏
global m1 m2 L1 L2 Lc1 Lc2 I1 I2 g kd kp q_dd;
m1 = 0.5;       %kg
m2 = 0.5;       %kg
L1 = 0.75;        %m
L2 = 0.75;        %m
Lc1 = 0.375;       %m
Lc2 = 0.375;      %m
I1 = 0.00234;    %kg*m^2
I2 = 0.00234;    %kg*m^2
g = 9.81;
q_dd = [0;0];
kd = [80 0;
      0 80];
kp = [2500 0;
      0 2500];

%% Ëß£ode
t0 = 0;
tf = 10;
X0 = [0.0022 1.5019 0 0 5 5 5 5 5 5 5 5 5];   
[t,X] = ode45('traditionaladapitvesys',[t0 tf],X0);

%% backtrack
for i = 1:length(t)
    %??êÊÉ≥??ÑË?åË∑°
    xd(i) = 0.8 + 0.2*cos(-pi/2 + pi/5*t(i));
    yd(i) = 1 + 0.2*sin(-pi/2 + pi/5*t(i));
    q2d(i) = acos((xd(i)^2 + yd(i)^2 - L1^2 - L2^2)/(2*L1*L2));                   %Á¨¨‰?È¶¨È?îÊ?ËΩâÁ?ÑË?íÂ∫¶
    q1d(i) = atan(yd(i)/xd(i)) - atan((L2*sin(q2d(i)))/(L1 + L2*cos(q2d(i))));    %Á¨¨‰?åÈ¶¨??îÊ?ËΩâÁ?ÑË?íÂ∫¶
    qd = [q1d;
          q2d];
    
    %ÂØ¶È?õÁ?ÑË?åË∑°
    x(i) = L1*cos(X(i,1)) + L2*cos(X(i,1) + X(i,2));
    y(i) = L1*sin(X(i,1)) + L2*sin(X(i,1) + X(i,2));
    q1 = X(i,1);
    q2 = X(i,2);
    q = [q1;
        q2];
    
    q1_d = X(i,3);
    q2_d = X(i,4);
    q_d = [q1_d;
           q2_d];
    
    xd_d = -0.04*pi*sin(-pi/2 + pi/5*t(i));
    yd_d = 0.04*pi*cos(-pi/2 + pi/5*t(i));
    J = [-L1*sin(q1d(i))-L2*sin(q1d(i)+q2d(i)) -L2*sin(q1d(i)+q2d(i));
          L1*cos(q1d(i))+L2*cos(q1d(i)+q2d(i)) L2*cos(q1d(i)+q2d(i))];
    qd_d = inv(J)*[xd_d;yd_d];
    
    xd_dd = -0.008*pi*pi*cos(-pi/2 + pi/5*t(i));
    yd_dd = -0.008*pi*pi*sin(-pi/2 + pi/5*t(i));
    J_d=[-L1*cos(q1d(i))*qd_d(1,1)-L2*cos(q1d(i)+q2d(i))*(qd_d(1,1)+qd_d(2,1)) -L2*cos(q1d(i)+q2d(i))*(qd_d(1,1)+qd_d(2,1));
         -L1*sin(q1d(i))*qd_d(1,1)-L2*sin(q1d(i)+q2d(i))*(qd_d(1,1)+qd_d(2,1)) -L2*sin(q1d(i)+q2d(i))*(qd_d(1,1)+qd_d(2,1))];
    qd_dd = inv(J)*([xd_dd;yd_dd] - J_d*qd_d);
    
    % D_hat
    D11 = X(i,5) + X(i,6) + X(i,7) + X(i,8)*(2*cos(X(i,2))) + X(i,9) + X(i,10);
    D12 = X(i,7) + X(i,8)*cos(X(i,2)) + X(i,10);
    D21 = X(i,7) + X(i,8)*cos(X(i,2)) + X(i,10);
    D22 = X(i,7) + X(i,10);
    D_hat = [D11 D12;D21 D22];

    % C_hat
    C11 = -X(i,8)*sin(X(i,2))*X(i,4);
    C12 = -X(i,8)*sin(X(i,2))*(X(i,3) + X(i,4));
    C21 = X(i,8)*sin(X(i,2))*X(i,3);
    C22 = 0;
    C_hat = [C11 C12;C21 C22];

    % G_hat
    G1 = (X(i,11) + X(i,12))*g*cos(X(i,1)) + X(i,13)*cos(X(i,1) + X(i,2));
    G2 = X(i,13)*cos(X(i,1) + X(i,2));
    G_hat = [G1;G2];
    
    tao(:,i) = D_hat*(qd_dd - kd*(q_d - qd_d) - kp*(q - qd(:,i))) + C_hat*q_d + G_hat;
end

%% plot
figure(1)
plot(x,y,'b');
hold on
plot(xd,yd,'--r');
%legend('Actual','Desired');
axis([0.59 1.01 0.74 1.21])
ylabel('Y(m)');
xlabel('X(m)');

figure(2)
subplot(2,1,1)
plot(t,X(:,1),'b');
hold on
plot(t,q1d,'--r')
%legend('Actual','Desired');
ylabel('q1 (rad)');
xlabel('Time(sec)');

subplot(2,1,2)
plot(t,X(:,2),'b');
hold on
plot(t,q2d,'--r')
%legend('Actual','Desired');
ylabel('q2 (rad)');
xlabel('Time(sec)');

figure(3)
subplot(2,1,1)
plot(t,tao(1,:));
ylabel('torque1 (N-m)');
xlabel('Time(sec)');

subplot(2,1,2)
plot(t,tao(2,:));
ylabel('torque2 (N-m)');
xlabel('Time(sec)');

x=X;%for animate