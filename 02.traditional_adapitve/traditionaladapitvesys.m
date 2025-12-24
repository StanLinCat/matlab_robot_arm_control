function qp = traditionaladapitvesys(t,x)

%宣告共用參數
global m1 m2 L1 L2 Lc1 Lc2 I1 I2 g kd kp q_dd gamma;

I = [1 0;
    0 1];
Q = 1*eye(4);
gamma = 0.01*eye(9);

q1 = x(1);
q2 = x(2);
q = [q1;
     q2];

q1_d = x(3);
q2_d = x(4);
q_d = [q1_d;
       q2_d];
   
p1 = m1*Lc1^2;                  %因為傳統適應性只能追常數，故須將系統參數與時間項分開，這就是 P 矩陣
p2 = m2*L1^2;
p3 = m2*Lc2^2;
p4 = m2*L1*Lc2;
p5 = I1;
p6 = I2;
p7 = m1*Lc1;
p8 = m2*L1;
p9 = m2*Lc2*g;
   
%% desired trajectory
xd = 0.8 + 0.2*cos(-pi/2 + pi/5*t);
yd = 1 + 0.2*sin(-pi/2 + pi/5*t);
q2d = acos((xd^2 + yd^2 - L1^2 - L2^2)/(2*L1*L2));
q1d = atan(yd/xd) - atan(L2*sin(q2d)/(L1 + L2*cos(q2d)));
qd = [q1d;
      q2d];
 
xd_d = -0.04*pi*sin(-pi/2 + pi/5*t);
yd_d = 0.04*pi*cos(-pi/2 + pi/5*t);
J=[-L1*sin(q1d)-L2*sin(q1d+q2d) -L2*sin(q1d+q2d);
    L1*cos(q1d)+L2*cos(q1d+q2d) L2*cos(q1d+q2d)];
qd_d = inv(J)*[xd_d;yd_d];
 
xd_dd = -0.004*pi*pi*cos(-pi/6 + pi/5*t);
yd_dd = -0.004*pi*pi*sin(-pi/6 + pi/5*t);
J_d = [-L1*cos(q1d)*qd_d(1,1)-L2*cos(q1d+q2d)*(qd_d(1,1)+qd_d(2,1)) -L2*cos(q1d+q2d)*(qd_d(1,1)+qd_d(2,1));
       -L1*sin(q1d)*qd_d(1,1)-L2*sin(q1d+q2d)*(qd_d(1,1)+qd_d(2,1)) -L2*sin(q1d+q2d)*(qd_d(1,1)+qd_d(2,1))];
qd_dd = inv(J)*([xd_dd;yd_dd] - J_d*qd_d);

%% Regressor
Y(1,1) = q_dd(1,1);
Y(1,2) = q_dd(2,1);
Y(1,3) = q_dd(1,1) + q_dd(2,1);
Y(1,4) = 2*cos(q2*q_dd(1,1)) + cos(q2*q_dd(2,1)) - 2*sin(q2*q1_d*q2_d) - sin(q2*q2_d^2);
Y(1,5) = q_dd(1,1);
Y(1,6) = q_dd(1,1) + q_dd(2,1);
Y(1,7) = cos(q1);
Y(1,8) = cos(q1);
Y(1,9) = cos(q1 + q2);
Y(2,1) = 0;
Y(2,2) = 0;
Y(2,3) = q_dd(1,1) + q_dd(2,1);
Y(2,4) = cos(q2*q_dd(1,1)) + sin(q2);
Y(2,5) = q_dd(2,1);
Y(2,6) = q_dd(2,1);
Y(2,7) = 0;
Y(2,8) = 0;
Y(2,9) = cos(q1 + q2);

%% define matrix
D11 = p1 + p2 + p3 + p4*(2*cos(q2)) + p5 + p6;
D12 = p3 + p4*cos(q2) + p6;
D21 = p3 + p4*cos(q2) + p6;
D22 = p3 + p6;
D=[D11 D12;
   D21 D22];

C11 = -p4*sin(q2)*q2_d;
C12 = -p4*sin(q2)*(q1_d + q2_d);
C21 = p4*sin(q2)*q1_d;
C = [C11 C12;
     C21 0];

G11 = (p7 + p8)*g*cos(q1) + p9*cos(q1 + q2);
G21 = p9*cos(q1 + q2);
G = [G11;
     G21];
 
%% Estimator
% D_hat
D11 = x(5) + x(6) + x(7) + x(8)*(2*cos(q2)) + x(9) + x(10);
D12 = x(7) + x(8)*cos(q2) + x(10);
D21 = x(7) + x(8)*cos(q2) + x(10);
D22 = x(7) + x(10);
D_hat = [D11 D12;D21 D22];

% C_hat
C11 = -x(8)*sin(q2)*q2_d;
C12 = -x(8)*sin(q1_d + q2_d);
C21 = x(8)*sin(q2)*q1_d;
C22 = 0;
C_hat = [C11 C12;C21 C22];

% G_hat
G1 = (x(11) + x(12))*g*cos(q1) + x(13)*cos(x(1) + x(2));
G2 = x(13)*cos(x(1) + x(2));
G_hat = [G1;G2];

%% Error dynamics
e = q - qd;
e_d = q_d - qd_d;
Xe = [e' e_d']';
A=[0 0 I(1,1) I(1,2);
    0 0 I(2,1) I(2,2);
    -kp(1,1) -kp(1,2) -kd(1,1) -kd(1,2);
    -kp(2,1) -kp(2,2) -kd(2,1) -kd(2,2)];
B=[0 0;
    0 0;
    I(1,1) I(1,2);
    I(2,1) I(2,2)];
P=lyap(A',Q);

%% controller
tao = D_hat*(qd_dd - kd*(q_d - qd_d) - kp*(q - qd)) + C_hat*q_d + G_hat;

%% ODE
qp(1,1) = q1_d;
qp(2,1) = q2_d;
qp(3:4,1) = inv(D)*(tao - C*q_d - G);
q_dd(1:2,1) = inv(D)*(tao - C*q_d - G);
qp(5:13,1) = -inv(gamma)*(inv(D_hat)*Y)'*B'*P*Xe;

t
end


