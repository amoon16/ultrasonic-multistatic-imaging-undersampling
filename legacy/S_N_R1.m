clear all
%
Nt = 128;
Nr = 128;
Ns = 32;
% Im(:,:)=U(31,:,:);
% mesh(Im),view(2)
d = 0.08;
stp = 1*sqrt(2);
x = 0:8;
y = 0:8;
k=1;
for i=1:9
    for j=1:9
        if(x(j)+(y(i))>=4 && 8-x(j)+(8-y(i))>=4)% && ~((y(i))==4 && (x(j))==4))
            Rx(k,1)= -(x(j)+y(i)*0.5-6)*d;
            Rx(k,2)= -(y(i)-4)*d*sqrt(3)/2;
            k = k + 1;
        end
    end
end
%  plot(Rx(:,1)*100,Rx(:,2)*100,'o'), hold on
%
d = 0.012;
x = 0:6;
y = 0:6;
k=1;
for i=1:7
    for j=1:7
        if(x(j)+(y(i))>=3 && (6-x(j)+6-y(i))>=3)
            Tx(k,2)=-(x(j)+y(i)*0.5-4.5)*d;
            Tx(k,1)=(y(i)-3)*d*sqrt(3)/2;
            k = k + 1;
        end
    end
end
indx = [1:11,14:18,20:24,27:37];
figure
hold on, plot(Tx(:,1)*100,Tx(:,2)*100,'.'),plot(Rx(:,1)*100,Rx(:,2)*100,'o'),
hold on, xlabel('x, см'), ylabel('y, см'), colormap(gray)
legend('Излучатель','Приёмник')

% Rx1 = [Rx, zeros(size(Rx(:,1)))];
% % stp = 0.05;
% [RxDir, locations]=  directivity(4e4,Rx1, [0,0,0.4],0.5*2,stp/10,c2);%ones(size(Rx(:,1)))

% Tx1 = [Tx(indx,:), zeros(size(Tx(indx,1)))];
% [TxDir, locations]=  directivity(4e4,Tx1, [0,0,0.4],0.5*2,stp/10,ones(size(indx)));%
% mesh(abs(TxDir))

% figure,mesh(abs(RxDir.*TxDir))
%%
% wv = cwtft2(IM);

Ny = 256;
Nx = 256;
Nz = 64;
nx = 0:Nx-1;
ny = 0:Ny-1;
nz = 0:Ny-1; 
DX = 0.78;
DY = 0.78;
DZ = 0.8;
X = (nx/Nx-0.5)*DX;
Y = (ny/Ny-0.5)*DY;
Z = nz/Nz*DZ+0.05;

c = 340;
TTX0 = Tx;
Ns = length(TTX0);
% plot(TTX(:,1),TTX(:,2))
%%
%
f1 = 38000;
f2 = 43000;
dt=1/18088;
Nt=128;
h = 0.3;
Nf = 16;
nf = 0:Nf-1;
F = f1 + (f2-f1)/Nf*nf;
K = 2*pi*F/c;
Gnf = zeros(Nf,Nx,Ny);
for nx = 1:Nx
    for ny = 1:Ny
        r = sqrt(X(nx)^2+ Y(ny)^2+ h^2);
        Gnf(:,nx,ny) = exp(1i*K*r)/r*exp(-((nx-Nx/2)^2+(ny-Ny/2)^2)/(Nx*0.55)^2);
    end
end
FGnf = zeros(size(Gnf));
for k=1:Nf
    IM(:,:) = Gnf(k,:,:);
    FGnf(k,:,:) = fft2(fftshift(IM));
end
SD = zeros(Nx,Ny);
for i=1:Ns
    x = TTX0(i,2)*Nx/DX+Nx/2; y = TTX0(i,1)*Ny/DY+Ny/2;
    nx = floor(x); ny = floor(y);
    kx = x-nx; ky = y-ny;
    for mx = [-4:4]*1
        for my = [-4:4]*1
            SD(nx+mx,ny+my) = exp(-((mx-kx)^2+(my-ky)^2))+SD(nx+mx,ny+my) ;
        end
    end  
end
% IM(:,:) = Gnf(1,:,:);
figure, mesh(abs(SD)),view(2);
%% figure, mesh(real(SD)),view(2);
RD = zeros(Nx,Ny);
Nrr=61;
for i=1:Nrr
    x = Rx(i,2)*Nx/DX+Nx/2; y = Rx(i,1)*Ny/DY+Ny/2;
    nx = floor(x); ny = floor(y);
    kx = x-nx; ky = y-ny;
%     if(i~=31)
        for mx = [-4:4]*1
            for my = [-4:4]*1
                RD(nx+mx,ny+my) =exp(-((mx-kx)^2+(my-ky)^2))+RD(nx+mx,ny+my) ;% c2(i)*
            end
        end  
%     end
%     RD(nx+[-2:2],ny+[-2:2])= RD(nx+[-2:2],ny+[-2:2])*c2(i);
end
figure, mesh(real(RD)),view(2);

%% 
PTnf = zeros(Nf,Nx,Ny);
FSD = fft2(SD);
FRD = fft2(RD);
PRnf = zeros(Nf,Nx,Ny);
for k=1:Nf
    dd(:,:) = Gnf(k,:,:);
    PTnf(k,:,:) = ifft2(FSD.*fft2(dd));
    PRnf(k,:,:) = ifft2(FRD.*fft2(dd));
end
IM(:,:) =PTnf(1,:,:);
figure, mesh(-fftshift(abs(IM))),view(2);colormap(gray)
IM(:,:) =PRnf(1,:,:);
figure, mesh(-fftshift(abs(IM))),view(2);colormap(gray)

%%
stp = 0.05;
x = X;%(DX/Nx/stp*(0:Nx-1)-7.3);
y = Y;%(DY/Ny/stp*(0:Ny-1)-7.3);
% plot(1:Nx,-y)
M = zeros(Nx,Ny);
lamda=340/40000;
for i=1:length(x)
    for j=1:length(y)
        if(sqrt((x(i)+0.1*0)^2+(y(j)+0.1*0)^2)<0.01)%
            M(i,j) = 1;
        end
    end
end
figure, mesh(X,Y,M),view(2);
%%
dist = zeros(Ns,Nx,Ny);
for s = 1:Ns
    for i=1:Nx
        for j=1:Ny
            dist(s,i,j) = sqrt((TTX0(s,1)-X(i))^2+(TTX0(s,2)-Y(j))^2+h^2);
        end
    end
end
IM(:,:) =dist(37,:,:);
% figure, mesh(real((IM))),view(2);
%%
tmp = zeros(Nx,Ny);
tmp0 = zeros(Nx,Ny);
Unf = zeros(Nf,Ns,Nx,Ny);
for k=1:Nf
    tmp0(:,:) = FGnf(k,:,:);
    for s = 1:Ns
        tmpa(:,:) = dist(s,:,:);
        tmp(:,:) = M(:,:).*exp(1i*K(k)*tmpa);%./tmpa;
        Unf(k,s,:,:) = ifft2(fft2(tmp).*tmp0);
    end
end
IM(:,:) = Unf(1,19,:,:);
figure, mesh(abs((IM))),view(2);

%%
U1nf = zeros(Nf,Ns,Nx,Ny);
for k=1:Nf
    for s = 1:Ns
        tmp0(:,:) = Unf(k,s,:,:);
        U1nf(k,s,:,:) = (RD.*tmp0);
    end
end
IM(:,:) = U1nf(1,10,:,:);
figure, mesh(abs((IM))),view(2);

%
U2nf = zeros(Nf,Ns,Nx,Ny);
for k=1:Nf
    tmp0(:,:) = conj(FGnf(k,:,:));
    for s = 1:Ns
        tmp1(:,:) = U1nf(k,s,:,:);
%         tmp1(:,:) = UFnf(k,s,:,:);
        tmp1 = fft2(tmp1);
        U2nf(k,s,:,:) = ifft2((tmp1).*tmp0);
    end
end
IM(:,:) = U2nf(2,2,:,:);
figure, mesh(real((IM))),view(2);


%
U3nf = zeros(Ns,Nf,Nx,Ny);
% U3nf0 = zeros(Nf,Nx,Ny);

sm=0;
% sm2 = 0;
for s = 1:Ns
    sm=0;
    for k=1:Nf
        tmp0(:,:) =U2nf(k,s,:,:);
        tmp(:,:) =  exp(-1i*K(k)*dist(s,:,:));
        sm= 0*sm +tmp.*tmp0;
%         sm2 = sm2 + New_UFSnf(k,s,:,:);
  
    U3nf(s,k,:,:)=sm;
%     U3nf0(k,:,:)=sm2;
    end
end
Im(:,:) = U3nf(1,1,:,:);
figure, mesh(abs((IM))),view(2);
% sm(:,:)= U3nf(1,1,:,:);
U4nf = zeros(Nf,Nx,Ny);
for k=1:Nf
    sm = 0;
    for s=1:Ns
        dd(:,:) = U3nf(s,k,:,:);
        sm = sm + dd;
    end
    U4nf(k,:,:) = sm;
end
sm(:,:)= U4nf(1,:,:);
figure, mesh(abs((sm))),view(2);
for k=2:Nf
    dd(:,:) = U4nf(k,:,:);
    sm = sm + dd;
end
smlr = M.*abs(sm);
bgr = abs(sm)-smlr;
figure, mesh(X*100,Y*100,-abs((sm))),view(2), colormap('gray'), axis(100*[-DX/2-0.01,DX/2+0.01,-DX/2-0.01,DX/2+0.01])
xlabel('x, см'), ylabel('y, см')
% figure, mesh(X*100,Y*100,-abs((M))),view(2), colormap('gray'), axis(100*[-DX/2-0.01,DX/2+0.01,-DX/2-0.01,DX/2+0.01])
% xlabel('x, см'), ylabel('y, см')
% figure, mesh(X*100,Y*100,-smlr),view(2), colormap('gray'), axis(100*[-DX/2-0.01,DX/2+0.01,-DX/2-0.01,DX/2+0.01])
% xlabel('x, см'), ylabel('y, см')
% figure, mesh(X*100,Y*100,-bgr),view(2), colormap('gray'), axis(100*[-DX/2-0.01,DX/2+0.01,-DX/2-0.01,DX/2+0.01])
% xlabel('x, см'), ylabel('y, см')

Esig = sum(smlr(:))^2;
Ense = sum(bgr(:))^2;
Esig/Ense
10*log(Esig/Ense)