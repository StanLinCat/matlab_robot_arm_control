function qp = everythingknowsys(t,x)

%å®???Šå…±?”¨??ƒæ•¸
global m1 m2 L1 L2 Lc1 Lc2 I1 I2 g kd kp;

q1 = x(1);
q2 = x(2);
q = [q1;
     q2];

q1_d = x(3);
q2_d = x(4);
q_d = [q1_d;
       q2_d];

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
 
xd_dd = -0.008*pi*pi*cos(-pi/2 + pi/5*t);
yd_dd = -0.008*pi*pi*sin(-pi/2 + pi/5*t);
J_d = [-L1*cos(q1d)*qd_d(1,1)-L2*cos(q1d+q2d)*(qd_d(1,1)+qd_d(2,1)) -L2*cos(q1d+q2d)*(qd_d(1,1)+qd_d(2,1));
       -L1*sin(q1d)*qd_d(1,1)-L2*sin(q1d+q2d)*(qd_d(1,1)+qd_d(2,1)) -L2*sin(q1d+q2d)*(qd_d(1,1)+qd_d(2,1))];
qd_dd = inv(J)*([xd_dd;yd_dd] - J_d*qd_d);

%% define matrix
D11 = m1*Lc1^2 + m2*(L1^2 + Lc1^2 + 2*L1*Lc1*cos(q2)) + I1 + I2;
D12 = m2*(Lc2^2 + L1*Lc2*cos(q2)) + I2;
D21 = m2*(Lc2^2 + L1*Lc2*cos(q2)) + I2;
D22 = m2*Lc2^2 + I2;
D=[D11 D12;
   D21 D22];

C11 = -m2*L1*Lc2*sin(q2)*q2_d;
C12 = -m2*L1*Lc2*sin(q2)*(q1_d + q2_d);
C21 = m2*L1*Lc2*sin(q2)*q1_d;
C = [C11 C12;
     C21 0];

G11 = (m1*Lc1 + m2*L1)*g*cos(q1) + m2*Lc2*g*cos(q1 + q2);
G21 = m2*Lc2*g*cos(q1 + q2);
G = [G11;
     G21];
     
tao = D*(qd_dd - kd*(q_d - qd_d) - kp*(q - qd)) + C*q_d + G;
 
%% ODE
qp(1,1) = q1_d;
qp(2,1) = q2_d;
qp(3:4,1) = inv(D)*(tao - C*q_d - G);

t
end


