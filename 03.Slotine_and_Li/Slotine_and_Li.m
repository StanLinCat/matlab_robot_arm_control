clear;
clf;
clc;
close all;

%% ÂÆ???äÂÖ¨?î®ËÆäÊï∏
global m1 m2 L1 L2 Lc1 Lc2 I1 I2 g kd kp Lambda;
m1 = 0.5;       %kg
m2 = 0.5;       %kg
L1 = 0.75;        %m
L2 = 0.75;        %m
Lc1 = 0.375;       %m
Lc2 = 0.375;      %m
I1 = 0.00234;    %kg*m^2
I2 = 0.00234;    %kg*m^2
g = 9.81;       
kd = [40 0;
      0 40];
kp = [400 0;
      0 400];

%% Ëß£ode
global cycle_time; %¶h§÷¨Ì¬‡ßπ§@∞È∂g¥¡
sampling_time=0.001;
t0 = 0;
tf = 10;
cycle_time=tf+0.1;

X0 = [0.0022 1.5019 0 0 0.75 0.75 0.75 0.75 0.75 0.75 0.75 0.75];   
[t,X] = ode45('Slotine_and_Lisys',[t0:sampling_time:tf],X0,1.e-6);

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
    
    e(i,1) = X(i,1) - q1d(i);
    e(i,2) = X(i,2) - q2d(i);
    e_d(i,1) = X(i,3) - qd_d(1);
    e_d(i,2) = X(i,4) - qd_d(2);
    
    s = [e_d(i,1);e_d(i,2)] + Lambda*[e(i,1);e(i,1)];
    v = qd_d - Lambda*[e(i,1);e(i,1)];
    v_d = qd_dd - Lambda*[e_d(i,1);e_d(i,2)];
    
    Y(1,1) = v_d(1);
    Y(1,2) = v_d(2);
    Y(1,3) = cos(X(i,2)) * v_d(1);
    Y(1,4) = cos(X(i,2))*v_d(2) + sin(X(i,2))*(X(i,3) + X(i,4))*v(2);
    Y(1,5) = cos(X(i,1));
    Y(1,6) = cos(X(i,1) + X(i,2));
    Y(2,1) = 0;
    Y(2,2) = v_d(1) + v_d(2);
    Y(2,3) = 0;
    Y(2,4) = cos(X(i,2))*v(1) + sin(X(i,2))*X(i,3)*v(1);
    Y(2,5) = 0;
    Y(2,6) = cos(X(i,1) + X(i,2));
    p_hat = X(i,7:12)';
    
    tao(:,i) = Y*p_hat - kd*s;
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