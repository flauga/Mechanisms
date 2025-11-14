clc
clear all
close all

%INPUTS
TH12=59.99;   %INPUT ANGLE (LINK 2 RELATIVE TO LINK 1)
%L1=14;       %VARYING LINK 1 HERE
%L2=41;
%L3=13;
%L4=38;
TH1F=40;
%THFT2=66.7;   %FINGER TIP FORCE ANGLE (RELATIVE TO LT2)
TD=704.70;

%INPUTS (BASED ON TIP LOCATION)
LT1=31.59;
%LT2=18.67;
%TH3A=171.98;
TH3B=4.727;
%TH3C=3.29;

L1=10:0.1:16;
%L2=39:0.1:45;
L3=11:0.1:17;
%L4=34:0.1:40;

for j=1:length(L3)
for i=1:length(L1)

L2(i)=41;
L4(i)=38;
LT2(i)=sqrt(L3(j)^2+LT1^2-(2*L3(j)*LT1*cosd(TH3B)));
TH3CR(i)=asin(L3(j)*sind(TH3B)/LT2(i));
TH3C(i)=rad2deg(TH3CR(i));
TH3A(i)=180-TH3B-TH3C(i);

%GRASHOF CONDITION CHECK
T1(i)=L1(i)+L3(j)-L2(i)-L4(i);
T2(i)=L4(i)+L1(i)-L2(i)-L3(j);
T3(i)=L4(i)+L3(j)-L2(i)-L1(i);

TH2F=TH12+TH1F;
K1(i)=L1(i)/L2(i);
K2(i)=L1(i)/L4(i);
K3(i)=(L2(i)^2-L3(j)^2+L4(i)^2+L1(i)^2)/(2*L2(i)*L4(i));
A(i)=cosd(TH12)-K1(i)-K2(i)*cosd(TH12)+K3(i);
B(i)=-2*sind(TH12);
C(i)=K1(i)-(K2(i)+1)*cosd(TH12)+K3(i);
TH14R(i)=(2*atan(((-B(i)+sqrt(B(i)^2-(4*A(i)*C(i))))/(2*A(i)))));
TH14(i)=rad2deg(TH14R(i));
TH4F(i)=TH14(i)+TH1F;
TH13R(i)=pi()-asin((L4(i)*sin(TH14R(i))-L2(i)*sind(TH12))/L3(j));
TH13(i)=rad2deg(TH13R(i)); %THIS CHANGES AT TH12=-0.61
TH3F(i)=TH13(i)+TH1F;
THT2(i)=TH3F(i)+TH3A(i)-180;
THT1(i)=THT2(i)+TH3C(i);
THFT2(i)=270-THT2(i);
TH3E(i)=THFT2(i)-TH3C(i);
THTF(i)=TH3F(i)-TH3B-TH3C(i)-180+THFT2(i);
TH3I(i)=THT2(i)-TH4F(i);
TH3J(i)=TH3A(i)-TH3I(i);
TH3L(i)=180-TH3J(i)-TH3B;
TH3K(i)=180-TH3L(i);
LT11(i)=sind(TH3I(i))/sind(TH3K(i))*LT2(i);
LT12(i)=LT1-LT11(i);
TH3G(i)=180-TH3E(i)-TH3L(i);
LF2(i)=sind(TH3L(i))/sind(TH3G(i))*LT11(i);
LF3(i)=sind(TH3E(i))/sind(TH3L(i))*LF2(i);
LF1(i)=sqrt(LF3(i)^2+LT12(i)^2-2*LF3(i)*LT12(i)*cosd(TH3K(i)));
TH3D(i)=rad2deg(asin(LF2(i)*sind(TH3E(i))/LF1(i)));
TH3H(i)=180-TH3K(i)-TH3D(i);
TH3FF(i)=TH3G(i)+TH3H(i);
THF32(i)=TH3F(i)-TH3B-TH3D(i);
THF32X(i)=90+TH2F-THF32(i);
F32(j,i)=TD/(L2(i)*cosd(THF32X(i)));
F32g(j,i)=F32(j,i)*1000/9.81;
THF32X2(i)=THF32(i)+90-TH3F(i);
FT(j,i)=F32(j,i)*L3(j)*cosd(THF32X2(i))/LT2(i);
FTg(j,i)=1000*FT(j,i)/9.81;
THF42X(i)=90-THFT2(i)+THT1(i)-THT2(i);
THF42X2(i)=TH4F(i)+90-THT1(i);
F34(j,i)=(FT(j,i)*LT1*cosd(THF42X(i)))/(L3(j)*cosd(THF42X2(i)));
F34g(j,i)=1000*F34(j,i)/9.81;
F12(j,i)=F32(j,i);
F12g(j,i)=F32g(j,i);

end
end

%x=13;
%y=900:1050;

[row, col] = find(ismember(FTg, max(FTg(:))));
x=['The best value for L1 is ',num2str(L1(col))];
disp(x)
y=['The best value for L3 is ',num2str(L3(row))];
disp(y)

plot3(L1,L3,FTg), xlabel ('LINK 1 LENGTH (mm)'), ylabel ('LINK 3 LENGTH (mm)'), zlabel ('FINGER TIP FORCE (g)'), title ('FINGER TIP FORCE VS LINKS 1 & 3 LENGTH'), grid on
%plot(x*ones(size(y)),y,'color','r')
%hold off

%figure(2)
%hold on
%plot (L1,F32g)
%plot (L1,F34g), xlabel ('LINK 1 LENGTH (mm)'), ylabel ('REACTION FORCE (g)'), title ('REACTION FORCES VS LINK 1 LENGTH'), grid on, legend('LINK 1/2 & LINK 2/3 REACTION FORCE','LINK 1/4 & LINK 3/4 REACTION FORCE')
%hold off


