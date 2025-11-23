clear all;
close all;
clc;

%%
% 设置参数
track = 'des_GS';
mli = 51;
gammaflt = 128;
inf_list = importdata('E:\工作\Fortran\桃坪乡\相位梯度\asc\inf_list.txt');
diffpath = 'F:\桃坪乡滑坡\asc\stacking';        
ccpath = 'F:\桃坪乡滑坡\asc\stacking';          
diffname = '.diff.int.gacos.utm.sm';          
ccname = '.corr.utm'; 
% line=529;pixel=588;%des
line = 1032; pixel = 1110; % asc
pnum = size(inf_list,1);

%%
% 计算基线时间差
DateVector1 = datevec(num2str(inf_list(:,1)), 'yyyymmdd');
DateVector2 = datevec(num2str(inf_list(:,2)), 'yyyymmdd');
decy1 = decyear(DateVector1);
decy2 = decyear(DateVector2);
baseline = decy2 - decy1; 
time_matrix=repmat(baseline',line*pixel,1);
% 初始化累加变量
meancc = zeros(line, pixel);
grad_east = zeros(line, pixel);
grad_north = zeros(line, pixel);
grad_northeast = zeros(line, pixel);
grad_southeast = zeros(line, pixel);
step = 3;
for k = 1:pnum
    tic;
    pair = strcat(num2str(inf_list(k,1)), '-', num2str(inf_list(k,2)));
    intname = fullfile(diffpath, pair, [pair, diffname]);
    cohname = fullfile(ccpath, pair, [pair, ccname]);
    % 读取数据
    diff_tmp = freadbkbig(intname, line, 'cpxfloat32');
    cc = freadbkbig(cohname, line, 'float32');
    % 计算各方向的相位梯度
    % 东向
    grad_east_tmp = circshift(diff_tmp, -step, 2) .* conj(circshift(diff_tmp, step, 2));
    grad_diff_east = angle(grad_east_tmp);
    clear grad_east_tmp;
    % 北向
    grad_north_tmp = circshift(diff_tmp, -step, 1) .* conj(circshift(diff_tmp, step, 1));
    grad_diff_north = angle(grad_north_tmp);
    clear grad_north_tmp;
    % 东北向
    grad_northeast_tmp = circshift(diff_tmp, [-step step]) .* conj(circshift(diff_tmp, [step -step]));
    grad_diff_northeast = angle(grad_northeast_tmp);
    clear grad_northeast_tmp;
    % 东南向
    grad_southeast_tmp = circshift(diff_tmp, [step step]) .* conj(circshift(diff_tmp, [-step -step]));
    grad_diff_southeast = angle(grad_southeast_tmp);
    clear grad_southeast_tmp;
    % 时间加权累加
    grad_east = grad_east + grad_diff_east * time_matrix(k);
    grad_north = grad_north + grad_diff_north * time_matrix(k);
    grad_northeast = grad_northeast + grad_diff_northeast * time_matrix(k);
    grad_southeast = grad_southeast + grad_diff_southeast * time_matrix(k);
    % 累积相关系数
    meancc = meancc + cc;
    toc;
end

% 归一化累积相位梯度
sum_baseline = sum(baseline.^2);
grad_east = grad_east ./ sum_baseline;
grad_north = grad_north ./ sum_baseline;
grad_northeast = grad_northeast ./ sum_baseline;
grad_southeast = grad_southeast ./ sum_baseline;

% 计算平均相关系数
meancc = meancc / pnum;
figure;imagesc(meancc);colormap jet;colorbar;
lll=fwritebkbig(meancc,strcat(num2str(track),'_',num2str(line),'_',num2str(pixel),'_cc'),'float32');
% ccc=freadbkbig(strcat(num2str(track),'_',num2str(line),'_',num2str(pixel),'_cc'),line,'float32');
% figure;imagesc(ccc);colormap jet;colorbar;
% num=find(meancc<0.5);
%  grad_east(num)=NaN;
%  grad_north(num)=NaN;
%  grad_northeast(num)=NaN;
%  grad_southeast(num)=NaN;
savename = strcat('ph_grad_step',num2str(step),'_mli',num2str(mli),'_intflt',num2str(gammaflt),'_',num2str(track));
save(savename,'grad_east','grad_north','grad_northeast','grad_southeast');
%%
step=3;
flt=7;
filter_wins=[flt flt];
%
allvar={'grad_east','grad_north','grad_northeast','grad_southeast'};
ph_grad_flt_all1 = zeros(line,pixel);
savename1 = ['ph_grad_step',num2str(step),'_mli',num2str(mli),'_intflt',num2str(gammaflt),'_',num2str(track)];
savename3 = ['ph_grad_step',num2str(step),'_flt',num2str(flt),'_mli',num2str(mli),'_intflt',num2str(gammaflt),'_',num2str(track)];
savename4 = ['ph_grad_step',num2str(step),'_flt',num2str(flt),'_mli',num2str(mli),'_intflt',num2str(gammaflt),'_',num2str(track),'_4dirction'];
savename5 = ['ph_grad_step',num2str(step),'_flt',num2str(flt),'_mli',num2str(mli),'_intflt',num2str(gammaflt),'_',num2str(track),'_4dirction_result.txt'];
for k = 1:length(allvar)
    var = cell2mat(allvar(k));
    tmp=load(savename1,var); 
    eval(['grad_tmp=tmp.',var,';']);
    grad_med_tmp = medfilt2(grad_tmp,filter_wins);
    eval([var,'_med=grad_med_tmp;']);
    ph_grad_flt_all1 = ph_grad_flt_all1 + grad_med_tmp.^2;
end
save(savename3,'grad_east_med','grad_north_med','grad_northeast_med','grad_southeast_med');
ph_grad_flt_all = sqrt(ph_grad_flt_all1/4);
figure;imagesc(ph_grad_flt_all);colormap jet;colorbar;
save(savename4,'ph_grad_flt_all');
% ccc=freadbkbig(strcat(num2str(track),'_',num2str(line),'_',num2str(pixel),'_cc'),line,'float32');
% figure;imagesc(ccc);colormap jet;colorbar;
% num=find(ccc<0.5);
% ph_grad_flt_all(num)=NaN;
% effnum=find(~isnan(ph_grad_flt_all));
% ph_grad_flt_all=ph_grad_flt_all(effnum);
%load devon;
in_low_high=[0.14 0.8];             
out_low_high=[0.001 1];          
gamma=0.8;
datain2=mat2gray(ph_grad_flt_all);
ph_grad_map=imadjust(datain2,in_low_high,out_low_high,gamma);
figure;imagesc(ph_grad_map);colormap jet;caxis([-1 1]);colorbar;

% 计算应变
% pr_r_asc=23.296200;
% pr_a_asc=27.908750;
pr_r_des=11.648645;
pr_a_des=13.954917;
wl=0.056;
az_strain_asc = grad_north_med ./ (-4*pi) * wl / pr_a_des;
ra_strain_asc = grad_east_med ./ (-4*pi) * wl / pr_r_des;
diag1_strain_asc = grad_northeast_med ./ (-4*pi) * wl / pr_r_des;
diag2_strain_asc = grad_southeast_med ./ (-4*pi) * wl / pr_r_des;
az_strain_asc = az_strain_asc * 10^6;
ra_strain_asc = ra_strain_asc * 10^6;
diag1_strain_asc = diag1_strain_asc * 10^6;
diag2_strain_asc = diag2_strain_asc * 10^6;

% 获取像素间距
% delta_r = pr_r_asc; % 距离向像素间距（单位：米）
% delta_a = pr_a_asc; % 方位向像素间距（单位：米）
delta_r = pr_r_des; % 距离向像素间距（单位：米）
delta_a = pr_a_des; % 方位向像素间距（单位：米）
% 计算对角线角度
theta_diag = atan2d(delta_a, delta_r); 

%output
%asc_geopar
% left_lon= 102.4066667 ;
% left_lat= 31.1050000 ;
% cha= 3.7037037e-04;
% A=left_lon:cha:left_lon+(pixel-1)*cha;
% B=left_lat:-cha:left_lat-(line-1)*cha;
% [lon,lat]=meshgrid(A,B);
% result=[lon(:) lat(:) ph_grad_map(:)];
% save(savename5,'result','-ascii');
% %save ph_grad_GS_step3_flt7_asc.txt result -ascii

%des_geopar
left_lon= 102.4025000 ;
left_lat= 31.1066667 ;
cha= 3.7037037e-04;
A=left_lon:cha:left_lon+(pixel-1)*cha;
B=left_lat:-cha:left_lat-(line-1)*cha;
[lon,lat]=meshgrid(A,B);
result=[lon(:) lat(:) ph_grad_map(:)];
save(savename5,'result','-ascii');
% %save ph_grad_GS_step3_flt7_des.txt result -ascii
