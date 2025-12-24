close all
%% 壓縮矩陣
compression=30;%100倍縮小
i=1;
angle1 =x(:,1)';
angle2 =x(:,2)';
samplingtime_comp=sampling_time*compression*0.1;
for a = 1:compression:length(t)
    angle1_comp(i)=angle1(a);
    angle2_comp(i)=angle2(a);
    t_comp(i,1)=t(a);
    i=i+1;
end

%% 動畫_Setting up enviroment
Z = [0 1.5];%出圖範圍
figure(5);
plot(Z, 1.5);
grid ON;
hold on;
O=[0;0;0;0];%原點

%% varibled to trajectory of end point.
i=1;
Bx = zeros(1,1);
By = zeros(1,1);

 %% animation
 for a=1:length(t_comp)
     [A1,B1]=Transform_robot_2axis(angle1_comp(a),angle2_comp(a),L1,L2);
     X = [O(1) A1(1) B1(1)];
     Y = [O(2) A1(2) B1(2)];
     Bx(i) = B1(1);
     By(i) = B1(2);
     i=i+1;
     Plot = plot(X,Y,'r','LineWidth',2);
     title(['time=',num2str(t_comp(a)),', Forward Kinenmatics']);
     figure(5);
     plot(Bx,By,'--g','LineWidth',1);
     pause(samplingtime_comp);
     delete(Plot);
     a
 end
 
 %% final posistion
 plot(X,Y,'r','LineWidth',3);
 
 %https://www.youtube.com/watch?v=BLP2Z_Uwf5g