clear all;

A3dlon    = load('Ash3dlon.dat');
A3dtopo   = load('Ash3delev.dat');
A3dtopoN   = load('Ash3delev_nosmooth.dat');
startx=200; starty=200;
width=1000; height=400;

% Now build the Ash3d grid examples
nx=200;
dz=1.5;
zbot= 0;
ztop=15;
nz=ztop/dz+1;
Z0=zeros(nx,nz);
Z1=zeros(nx,nz);
Z2=zeros(nx,nz);
Lon=zeros(nx,nz);
z0=linspace(zbot,ztop,nz);
s0=(z0(:))/(ztop);
for i=1:nx
  Lon(i,:)=A3dlon(i)-360.0;
end
for k=1:nz
  Z0(:,k)=z0(k);
  Z1(:,k)=z0(k)+A3dtopo(:);
  Z2(:,k)=A3dtopo(:) + s0(k)*(ztop-A3dtopo(:));%         ztop*(z0(i)-A3dtopo(:))./(ztop-A3dtopo(:));
end

if(1==1)
 figure(2, 'position',[startx,starty,width,height]);

 %subplot(3,1,1),plot(Lon,Z0,'k-',Lon',Z0','k-');hold on;
 subplot(4,1,1),plot(A3dlon-360,A3dtopoN,'b-','LineWidth',2);
 axis([-78 -72 0 ztop+5]);
 ylabel('Elev.')
 hold off;

 subplot(4,1,2),plot(Lon,Z0,'k-',Lon',Z0','k-');hold on;
 subplot(4,1,2),plot(A3dlon-360,A3dtopo,'b-','LineWidth',2);
 axis([-78 -72 0 ztop+5]);
 ylabel('Z_0')
 hold off;

 subplot(4,1,3),plot(Lon,Z1,'k-',Lon',Z1','k-');hold on;
 subplot(4,1,3),plot(A3dlon-360,A3dtopo,'b-','LineWidth',2);
 axis([-78 -72 0 ztop+5]);
 ylabel('Z_1')
 hold off;

 subplot(4,1,4),plot(Lon,Z2,'k-',Lon',Z2','k-');hold on;
 subplot(4,1,4),plot(A3dlon-360,A3dtopo,'b-','LineWidth',2);
 axis([-78 -72 0 ztop+5]);
 xlabel('Lon')
 ylabel('Z_2')
 hold off;
 print('Topo_Grids2.png','-dpng','-S1000,400');
end

