
clc;
clear;
close all;

%% 1. PLATE PROPERTIES AND PARAMETERS

a = 1.0;
b = 0.8;
E = 70e9;
nu = 0.3;
h = 0.01;
qz = 1000;

D = E*h^3/(12*(1-nu^2));

BC = 1;

% BC = 1 : Simply supported on all edges
% BC = 2 : Clamped at x = 0, remaining edges free

%% 2. MESH GENERATION

nx = 2;
ny = 2;

xnodes = linspace(0,a,nx+1);
ynodes = linspace(0,b,ny+1);

nn = (nx+1)*(ny+1);
ndof = 4*nn;

K = zeros(ndof,ndof);
F = zeros(ndof,1);

gp = [-sqrt(3/5),0,sqrt(3/5)];
gw = [5/9,8/9,5/9];

%% 3. ELEMENT ASSEMBLY

for ex = 1:nx
    for ey = 1:ny

        x1 = xnodes(ex);
        x2 = xnodes(ex+1);
        y1 = ynodes(ey);
        y2 = ynodes(ey+1);

        lex = x2-x1;
        ley = y2-y1;

        nodes = [(ex-1)*(ny+1)+ey,ex*(ny+1)+ey,(ex-1)*(ny+1)+ey+1,ex*(ny+1)+ey+1];

        edof = zeros(16,1);

        for i = 1:4
            for j = 1:4

                k = 4*(i-1)+j;

                ix = ceil(i/2);
                iy = ceil(j/2);

                inode = nodes((iy-1)*2+ix);

                dxflag = mod(i-1,2);
                dyflag = mod(j-1,2);

                dof = 1+dxflag+2*dyflag;

                edof(k) = 4*(inode-1)+dof;

            end
        end

        Ke = zeros(16,16);
        Fe = zeros(16,1);

        for ig = 1:3
            for jg = 1:3

                xi = gp(ig);
                eta = gp(jg);

                x = (x1+x2)/2+lex*xi/2;
                y = (y1+y2)/2+ley*eta/2;

                [Hx,Hx1,Hx2] = hermite(x,x1,x2);
                [Hy,Hy1,Hy2] = hermite(y,y1,y2);

                N = zeros(1,16);
                Nxx = zeros(1,16);
                Nyy = zeros(1,16);
                Nxy = zeros(1,16);

                for i = 1:4
                    for j = 1:4

                        k = 4*(i-1)+j;

                        N(k) = Hx(i)*Hy(j);
                        Nxx(k) = Hx2(i)*Hy(j);
                        Nyy(k) = Hx(i)*Hy2(j);
                        Nxy(k) = Hx1(i)*Hy1(j);

                    end
                end

                weight = gw(ig)*gw(jg)*lex*ley/4;

                Ke = Ke+D*(Nxx'*Nxx+Nyy'*Nyy+nu*(Nxx'*Nyy+Nyy'*Nxx)+2*(1-nu)*Nxy'*Nxy)*weight;

                Fe = Fe+N'*qz*weight;

            end
        end

        K(edof,edof) = K(edof,edof)+Ke;
        F(edof) = F(edof)+Fe;

    end
end

%% 4. IMPOSITION OF BOUNDARY CONDITIONS

fixed = [];

if BC == 1

    for ix = 1:nx+1
        for iy = 1:ny+1

            inode = (ix-1)*(ny+1)+iy;

            if ix == 1 || ix == nx+1 || iy == 1 || iy == ny+1
                fixed = [fixed,4*(inode-1)+1];
            end

            if ix == 1 || ix == nx+1
                fixed = [fixed,4*(inode-1)+3];
            end

            if iy == 1 || iy == ny+1
                fixed = [fixed,4*(inode-1)+2];
            end

        end
    end

elseif BC == 2

    for iy = 1:ny+1

        inode = iy;

        fixed = [fixed,4*(inode-1)+1,4*(inode-1)+2,4*(inode-1)+3,4*(inode-1)+4];

    end

end

fixed = unique(fixed);
free = setdiff(1:ndof,fixed);

%% 5. SOLUTION OF GLOBAL EQUATIONS

U = zeros(ndof,1);

U(free) = K(free,free)\F(free);

W = U(1:4:end);

disp('Nodal transverse displacements:');
disp(W);

fprintf('Flexural rigidity D = %.8e Nm\n',D);
fprintf('Maximum nodal displacement = %.8e m\n',max(W));
fprintf('Minimum nodal displacement = %.8e m\n',min(W));

%% 6. DISPLACEMENT CONTOUR PLOT

xplot = linspace(0,a,81);
yplot = linspace(0,b,81);

[X,Y] = meshgrid(xplot,yplot);

Z = zeros(size(X));

for ix = 1:length(xplot)
    for iy = 1:length(yplot)

        x = xplot(ix);
        y = yplot(iy);

        ex = min(floor(x/a*nx)+1,nx);
        ey = min(floor(y/b*ny)+1,ny);

        x1 = xnodes(ex);
        x2 = xnodes(ex+1);
        y1 = ynodes(ey);
        y2 = ynodes(ey+1);

        nodes = [(ex-1)*(ny+1)+ey,ex*(ny+1)+ey,(ex-1)*(ny+1)+ey+1,ex*(ny+1)+ey+1];

        [Hx,~,~] = hermite(x,x1,x2);
        [Hy,~,~] = hermite(y,y1,y2);

        w = 0;

        for i = 1:4
            for j = 1:4

                k = 4*(i-1)+j;

                jx = ceil(i/2);
                jy = ceil(j/2);

                inode = nodes((jy-1)*2+jx);

                dxflag = mod(i-1,2);
                dyflag = mod(j-1,2);

                dof = 1+dxflag+2*dyflag;

                gdof = 4*(inode-1)+dof;

                w = w+Hx(i)*Hy(j)*U(gdof);

            end
        end

        Z(iy,ix) = w;

    end
end

fprintf('Maximum displacement from contour grid = %.8e m\n',max(Z(:)));

figure;
contourf(X,Y,Z,30,'LineColor','none');
colorbar;
colormap(jet);
xlabel('x (m)');
ylabel('y (m)');
title('Transverse Displacement Contour');
axis equal tight;
set(gca,'FontSize',12);

%% 7. THREE-DIMENSIONAL DISPLACEMENT PLOT

figure;
surf(X,Y,Z);
shading interp;
colorbar;
colormap(jet);
xlabel('x (m)');
ylabel('y (m)');
zlabel('w (m)');
title('Kirchhoff-Love Plate Displacement');
axis tight;
set(gca,'FontSize',12);

%% 8. HERMITE SHAPE FUNCTIONS

function [H,H1,H2] = hermite(x,x1,x2)

L = x2-x1;
t = (x-x1)/L;

H = [(t-1)^2*(1+2*t),L*t*(t-1)^2,t^2*(3-2*t),L*t^2*(t-1)];

H1 = [(6*t^2-6*t)/L,3*t^2-4*t+1,(6*t-6*t^2)/L,3*t^2-2*t];

H2 = [(12*t-6)/L^2,(6*t-4)/L,(6-12*t)/L^2,(6*t-2)/L];

end
