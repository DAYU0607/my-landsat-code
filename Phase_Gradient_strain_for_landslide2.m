clear all;
close all;
clc;
% 加载升轨和降轨应变梯度数据
az_asc = load('az_asc.txt');       % NS方向 - 升轨
ra_asc = load('ra_asc.txt');       % EW方向 - 升轨
diag1_asc = load('diag1_asc.txt'); % 东北 - 升轨
diag2_asc = load('diag2_asc.txt'); % 东南 - 升轨

az_des = load('az_des.txt');       % NS方向 - 降轨
ra_des = load('ra_des.txt');       % EW方向 - 降轨
diag1_des = load('diag1_des.txt'); % 东北 - 降轨
diag2_des = load('diag2_des.txt'); % 东南 - 降轨

% lon_asc, lat_asc - 升轨数据的经纬度数组
left_lon_asc= 103.3776651 ;
left_lat_asc= 31.6201133 ;
cha= 1.3885000e-04;
line_asc=1032;pixel_asc=1110;
A=left_lon_asc:cha:left_lon_asc+(pixel_asc-1)*cha;
B=left_lat_asc:-cha:left_lat_asc-(line_asc-1)*cha;
[lon_asc,lat_asc]=meshgrid(A,B);

% lon_des, lat_des - 降轨数据的经纬度数组
left_lon_des= 103.3068516 ;
left_lat_des= 31.6426070 ;
cha= 2.7770000e-04;
line_des=529;pixel_des=588;
C=left_lon_des:cha:left_lon_des+(pixel_des-1)*cha;
D=left_lat_des:-cha:left_lat_des-(line_des-1)*cha;
[lon_des,lat_des]=meshgrid(C,D);

% 创建一个共同的新经纬度网格
lon_new = linspace(min([lon_asc(:); lon_des(:)]), max([lon_asc(:); lon_des(:)]), max(size(lon_asc, 2), size(lon_des, 2)));
lat_new = linspace(min([lat_asc(:); lat_des(:)]), max([lat_asc(:); lat_des(:)]), max(size(lat_asc, 1), size(lat_des, 1)));
[x_new, y_new] = meshgrid(lon_new, lat_new);

% 对升轨数据进行插值到新的经纬度网格
dV_asc_dy = interp2(lon_asc, lat_asc, az_asc, x_new, y_new, 'linear');      % NS方向应变梯度
dV_asc_dx = interp2(lon_asc, lat_asc, ra_asc, x_new, y_new, 'linear');      % EW方向应变梯度
dV_asc_dy1 = interp2(lon_asc, lat_asc, diag1_asc, x_new, y_new, 'linear');  % 东北
dV_asc_dx1 = interp2(lon_asc, lat_asc, diag2_asc, x_new, y_new, 'linear');  % 东南

% 对降轨数据进行插值
dV_des_dy = interp2(lon_des, lat_des, az_des, x_new, y_new, 'linear');      % NS方向应变梯度
dV_des_dx = interp2(lon_des, lat_des, ra_des, x_new, y_new, 'linear');      % EW方向应变梯度
dV_des_dy1 = interp2(lon_des, lat_des, diag1_des, x_new, y_new, 'linear');  % 东北
dV_des_dx1 = interp2(lon_des, lat_des, diag2_des, x_new, y_new, 'linear');  % 东南


% 初始化应变结果矩阵
dV_para_dx = zeros(size(dV_asc_dx));
dV_normal_dx = zeros(size(dV_asc_dx));
dV_para_dy = zeros(size(dV_asc_dx));
dV_normal_dy = zeros(size(dV_asc_dx));

% 对角线方向的应变结果矩阵
dV_para_dx1 = zeros(size(dV_asc_dx));
dV_para_dy1 = zeros(size(dV_asc_dx));
dV_normal_dx1 = zeros(size(dV_asc_dx));
dV_normal_dy1 = zeros(size(dV_asc_dx));

% 坡度和坡向
g = 20;  % 坡度
e = 20;  % 坡向

% 升轨和降轨的入射角和方位角
i_a = 39.2344;  % 升轨入射角
c_a = -10.1103402; % 升轨航向角
i_d = 39.2668;  % 降轨入射角
c_d = -169.9979078; % 降轨航向角

% 矩阵A_x的定义
a_asc = -cosd(i_a)*sind(g) + sind(i_a)*sind(c_a)*cosd(g)*cosd(e) - sind(i_a)*cosd(c_a)*cosd(g)*sind(e);
b_asc = sind(i_a)*sind(c_a)*sin(e) + sind(i_a)*cosd(c_a)*cosd(e);
a_des = -cosd(i_d)*sind(g) + sind(i_d)*sind(c_d)*cosd(g)*cosd(e) - sind(i_d)*cosd(c_d)*cosd(g)*sind(e);
b_des = sind(i_d)*sind(c_d)*sin(e) + sind(i_d)*cosd(c_d)*cosd(e);
A = [a_asc, b_asc;
       a_des, b_des];
% 循环遍历每个像素点
for row = 1:size(dV_asc_dx, 1)
    for col = 1:size(dV_asc_dx, 2)
        % 为当前像素构造 B_x 和 B_y
        B_x = [dV_asc_dx(row, col); dV_des_dx(row, col)];
        B_y = [dV_asc_dy(row, col); dV_des_dy(row, col)];
        B_x1 = [dV_asc_dx1(row, col); dV_des_dx1(row, col)];
        B_y1 = [dV_asc_dy1(row, col); dV_des_dy1(row, col)];
        % 使用最小二乘法解方程组
        AtA = A' * A;
        AtBx = A' * B_x;
        AtBx1 = A' * B_x1;
        AtBy = A' * B_y;
        AtBy1 = A' * B_y1;

        % 解方程组
        dV_x = AtA \ AtBx;
        dV_x1 = AtA \ AtBx1;
        dV_y = AtA \ AtBy;
        dV_y1 = AtA \ AtBy1;
%         % 计算逆矩阵
%          AtA_inv = inv(AtA);
% 
%         % 使用逆矩阵求解方程组
%          dV_x = AtA_inv * AtBx;
%          dV_y = AtA_inv * AtBy;

        % 分别存储解到对应的矩阵中
        dV_para_dx(row, col) = dV_x(1);
        dV_normal_dx(row, col) = dV_x(2);
        dV_para_dy(row, col) = dV_y(1);
        dV_normal_dy(row, col) = dV_y(2);
        dV_para_dx1(row, col) = dV_x1(1);
        dV_normal_dx1(row, col) = dV_x1(2);
        dV_para_dy1(row, col) = dV_y1(1);
        dV_normal_dy1(row, col) = dV_y1(2);
    end
end

DK = (dV_para_dx*sind(e) + dV_para_dy*cosd(e))/cosd(g) + (-dV_para_dx1*sind(50.174-e) + dV_para_dy1*cosd(50.174-e))/cosd(g);
DT = -(dV_normal_dx)*cosd(e) + (dV_normal_dy)*sind(e) - dV_normal_dx1*cosd(50.174-e) - dV_normal_dy1*sind(50.174-e);

%剪切应变计算
Exy = ((dV_normal_dy*cosd(e)+dV_normal_dx*sind(e))/cosd(g)+(dV_para_dy*sind(e)-dV_para_dx*cosd(e))+(-dV_normal_dx1*sind(50.174-e)+dV_normal_dy1*cosd(50.174-e))/cosd(g)+(-dV_para_dx1*cosd(50.174-e)-dV_para_dy1*sind(50.174-e)))*0.5;
Exx = DK;
Eyy = DT;
shear_strain = sqrt((Exy).^2 + (0.5 * (Exx -Eyy)).^2); 

% 应用中值滤波
shear_strain_filtered = medfilt2(shear_strain, [4 4]); 

%最大、最小主应变计算
 emax = 0.5 * (Exx + Eyy) + 0.5 * sqrt((Exx - Eyy).^2 + Exy.^2);
 emin = 0.5 * (Exx + Eyy) - 0.5 * sqrt((Exx - Eyy).^2 + Exy.^2);

% 计算最大主应变和最小主应变的方向角
theta_max = 0.5 * atan2d(2*Exy, Exx - Eyy);
theta_min = theta_max + 90; 

% 存储结果
AAA(:,1)=x_new(:);
AAA(:,2)=y_new(:);
AAA(:,3)=DT(:);
AAA(:,4)=theta_max(:); % 最大主应变方向角
BBB(:,1)=x_new(:);
BBB(:,2)=y_new(:);
BBB(:,3)=emin(:);
BBB(:,4)=theta_min(:); % 最小主应变方向角
save('DT.txt', 'AAA', '-ascii');
save('emin.txt', 'BBB', '-ascii');

lonlat = load("DT.txt");
A=find(lonlat(:,1)>=103.436&lonlat(:,1)<=103.460);
B=lonlat(A,:);
C=find(B(:,2)>=31.537&B(:,2)<= 31.562);
D=B(C,:);
save('DT_cut2.txt','D','-ascii');