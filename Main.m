load A   %% A is the complex sensing matrix 
load y   %% y is the complex one-bit data, quantized after noise-adding , SNR=0  
nrn=60; nan=60;  %% Size of the scene

%---------------------------------------%
k=4;     %% Scale factor \kappa
A=k*A;
itermax=5000;   err=1e-5;  K=30; AHY=A'*y;  alpha0=1e-4; AHYH=AHY'; %% Initial value

tic
gk=0;
xk=AHY/norm(AHY,'fro');
for ii=1:itermax
    % Step1: Gradient descent
    Axk=A*xk;
    dk=-AHY+A'*(tanh(real(Axk))+1i*tanh(imag(Axk)));
    ak=xk-alpha0*dk/2;       
    % Step2: Hard-Projection Procedure
    f=sort(abs(ak),'descend');
    fk=f(1:K);
    yk=zeros(nrn*nan,1);
    for jj=1:K
       b=find(abs(ak)==fk(jj));
       yk(b)=ak(b);
    end                   
    % Step3: Convergence Judagment 
    Ayk=A*yk;
    h1=2*cosh(real((1-1i)*Ayk))+2*cosh(real((-1-1i)*Ayk));
    hk=-real(AHYH*yk)+sum(log(h1));
   if norm(gk-hk)/(1+norm(gk))<err
         break;
   end
    norm(gk-hk)/(1+norm(gk))
    xk=yk;
    gk=hk;
end
toc

   % Imaging
Image=reshape(xk,nrn,nan);
figure;imagesc(abs(Image)/max(max(abs(Image))));colorbar;
xlabel('Azimuth Cells'); ylabel('Range Cells');

%%%%% Notion: The final result here may be slightly different from the one
%%%%% in our paper, since there conducts Monte-Carlo experiments. 


