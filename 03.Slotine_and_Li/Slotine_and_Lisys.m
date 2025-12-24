function qp = Slotine_and_Lisys(t,x)

%ÂÆ???äÂÖ±?î®??ÉÊï∏
global m1 m2 L1 L2 Lc1 Lc2 I1 I2 g kd gamma Lambda;

I = [1 0;
    0 1];
Q = 1*eye(4);
gamma = 0.01*eye(6);
Lambda = 8*eye(2);

q1 = x(1);
q2 = x(2);
q = [q1;
     q2];

q1_d = x(3);
q2_d = x(4);
q_d = [q1_d;
       q2_d];
   
p1 = m1*Lc1^2;                  %??†ÁÇ∫?Ç≥Áµ±ÈÅ©??âÊ?ßÂè™?ÉΩËøΩÂ∏∏?ï∏ÔºåÊ?ÖÈ?àÂ?áÁ≥ªÁµ±Â?ÉÊï∏??áÊ?ÇÈ?ìÈ?ÖÂ?ÜÈ??
p2 = m2*L1^2;
p3 = m2*Lc2^2;
p4 = m2*L1*Lc2;
p5 = I1;
p6=I2;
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
 
xd_dd = -0.008*pi*pi*cos(-pi/2 + pi/5*t);
yd_dd = -0.008*pi*pi*sin(-pi/2 + pi/5*t);
J_d = [-L1*cos(q1d)*qd_d(1,1)-L2*cos(q1d+q2d)*(qd_d(1,1)+qd_d(2,1)) -L2*cos(q1d+q2d)*(qd_d(1,1)+qd_d(2,1));
       -L1*sin(q1d)*qd_d(1,1)-L2*sin(q1d+q2d)*(qd_d(1,1)+qd_d(2,1)) -L2*sin(q1d+q2d)*(qd_d(1,1)+qd_d(2,1))];
qd_dd = inv(J)*([xd_dd;yd_dd] - J_d*qd_d);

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

%% Error dynamics
e = q - qd;
e_d = q_d - qd_d;

%% Slotine and Li's Modification
s = e_d + Lambda*e;
v = qd_d - Lambda*e;
v_d = qd_dd - Lambda*e_d;

%% Regressor
Y(1,1) = v_d(1);
Y(1,2) = v_d(2);
Y(1,3) = cos(q2)*v_d(1);
Y(1,4) = cos(q2)*v_d(2)-v(1)*sin(q2)*(q2_d) - sin(q2)*(q1_d + q2_d)*v(2);
Y(1,5) = cos(q1);
Y(1,6) = cos(q1 + q2);
Y(2,1) = 0;
Y(2,2) = v_d(1) + v_d(2);
Y(2,3) = 0;
Y(2,4) = cos(q2)*v(1) + sin(q2)*q1_d*v(1);
Y(2,5) = 0;
Y(2,6) = cos(q1 + q2);
p_hat = x(7:12);

%% controller
tao = Y*p_hat - kd*s;

%% ODE
qp(1,1) = q1_d;
qp(2,1) = q2_d;
qp(3:4,1) = inv(D)*(tao - C*q_d - G);
qp(7:12,1) = -inv(gamma)*Y'*s;          %update law

t
end


