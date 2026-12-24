% this program is written to calculate the vortex bound states of a three
% dimensional time-reversal invariant p-wave superconductor

% set the values of the parameters
m=1;
mu=1.5/m;
DLT=0.8;
DLTS=0.25;
dlt=0;
NUM=8;
NUM3=6;
a=2;% the radius of the vortex ring
b=a/2;% shift the center of vortex ring along x direction by b
c1=0;
c2=0;
NLT=20;% the number of low-energy states
NIT=1117;

% the parametes for the phases describing the effect of the vortex ring
PHEA=0;
PAX=a+0.5;
PAY=0;
PAZ=0;
PHEB=-pi;
PBX=a-0.5;
PBY=0;
PBZ=0;

%the coordinates
nx=zeros(NUM*NUM*NUM3,1);ny=zeros(NUM*NUM*NUM3,1);nz=zeros(NUM*NUM*NUM3,1);
for lts=1:NUM*NUM*NUM3
    nz(lts)=floor((lts-1)/(NUM*NUM))+1;
    ny(lts)=floor((lts-(nz(lts)-1)*NUM*NUM-1)/NUM)+1;
    nx(lts)=mod(lts-1,NUM)+1;
end

% the minimal building blocks: Pauli matrices
sgm0=[1,0;0,1];sgm1=[0,1;1,0];sgm2=[0,-1i;1i,0];sgm3=[1,0;0,-1];

% the 4x4 building blocks of the real-space Hamiltonian
GD=(3/m-mu)*kron(sgm3,sgm0);
GXP=-(1/(2*m))*kron(sgm3,sgm0)+(DLT/(2i))*kron(sgm1,sgm3);
GXM=-(1/(2*m))*kron(sgm3,sgm0)-(DLT/(2i))*kron(sgm1,sgm3);
GYP=-(1/(2*m))*kron(sgm3,sgm0)-(DLT/(2i))*kron(sgm2,sgm0);
GYM=-(1/(2*m))*kron(sgm3,sgm0)+(DLT/(2i))*kron(sgm2,sgm0);
GZP=-(1/(2*m))*kron(sgm3,sgm0)-(DLT/(2i))*kron(sgm1,sgm1);
GZM=-(1/(2*m))*kron(sgm3,sgm0)+(DLT/(2i))*kron(sgm1,sgm1);


%the first layer
MA=zeros(4*NUM,4*NUM);MB=zeros(4*NUM,4*NUM);MC=zeros(4*NUM,4*NUM);
for n1=1:NUM
    MA(4*(n1-1)+1:4*n1,4*(n1-1)+1:4*n1)=GD;
end
for n1=1:(NUM-1)
    MA(4*n1+1:4*(n1+1),4*(n1-1)+1:4*n1)=GXM;
end
for n1=1:(NUM-1)
    MA(4*(n1-1)+1:4*n1,4*n1+1:4*(n1+1))=GXP;
end
MA(4*(1-1)+1:4*(1-1)+4,4*(NUM-1)+1:4*(NUM-1)+4)=GXM;% add additional NUM*NUM hopping terms to recover the periodic boundary conditions
MA(4*(NUM-1)+1:4*(NUM-1)+4,4*(1-1)+1:4*(1-1)+4)=GXP;
for n1=1:NUM
    MB(4*(n1-1)+1:4*n1,4*(n1-1)+1:4*n1)=GYP;
end
MBP=MB';
for n1=1:NUM
    MC(4*(n1-1)+1:4*n1,4*(n1-1)+1:4*n1)=GZP;
end
MCP=MC';

%the second layer
MD=zeros(4*NUM*NUM,4*NUM*NUM);ME=zeros(4*NUM*NUM,4*NUM*NUM);
for n1=1:NUM
    MD(4*NUM*(n1-1)+1:4*NUM*n1,4*NUM*(n1-1)+1:4*NUM*n1)=MA;
end
for n1=1:(NUM-1)
    MD(4*NUM*n1+1:4*NUM*(n1+1),4*NUM*(n1-1)+1:4*NUM*n1)=MBP;
end
for n1=1:(NUM-1)
    MD(4*NUM*(n1-1)+1:4*NUM*n1,4*NUM*n1+1:4*NUM*(n1+1))=MB;
end
MD(4*NUM*(1-1)+1:4*NUM*(1-1)+4*NUM,4*NUM*(NUM-1)+1:4*NUM*(NUM-1)+4*NUM)=MBP;% add additional NUM*NUM hopping terms to recover the periodic boundary conditions
MD(4*NUM*(NUM-1)+1:4*NUM*(NUM-1)+4*NUM,4*NUM*(1-1)+1:4*NUM*(1-1)+4*NUM)=MB;
for n1=1:NUM
    ME(4*NUM*(n1-1)+1:4*NUM*n1,4*NUM*(n1-1)+1:4*NUM*n1)=MC;
end
MEP=ME';

%the third layer
HMT=zeros(4*NUM*NUM*NUM3,4*NUM*NUM*NUM3);
for n1=1:NUM3
    HMT(4*NUM*NUM*(n1-1)+1:4*NUM*NUM*n1,4*NUM*NUM*(n1-1)+1:4*NUM*NUM*n1)=MD;
end
for n1=1:(NUM3-1)
    HMT(4*NUM*NUM*n1+1:4*NUM*NUM*(n1+1),4*NUM*NUM*(n1-1)+1:4*NUM*NUM*n1)=MEP;
end
for n1=1:(NUM3-1)
    HMT(4*NUM*NUM*(n1-1)+1:4*NUM*NUM*n1,4*NUM*NUM*n1+1:4*NUM*NUM*(n1+1))=ME;
end
HMT(4*NUM*NUM*(1-1)+1:4*NUM*NUM*(1-1)+4*NUM*NUM,4*NUM*NUM*(NUM3-1)+1:4*NUM*NUM*(NUM3-1)+4*NUM*NUM)=MEP;% add additional NUM*NUM hopping terms to recover the periodic boundary conditions
HMT(4*NUM*NUM*(NUM3-1)+1:4*NUM*NUM*(NUM3-1)+4*NUM*NUM,4*NUM*NUM*(1-1)+1:4*NUM*NUM*(1-1)+4*NUM*NUM)=ME;

% We considered the p-wave pairing term in the above term, but we did't
% consider the phase describing the vortex ring. % Next we will add the
% phase on each pairing term. 
% the XP phase
for n1=1:(NUM*NUM*NUM3)
    if nx(n1)==NUM
        n1;
    else
        CSX0=(nx(n1)+nx(n1+1))/2-(NUM+1)/2;
        CSY0=(ny(n1)+ny(n1+1))/2-(NUM+1)/2;
        CSZ0=(nz(n1)+nz(n1+1))/2-(NUM3+1)/2;
        CSZ=-CSY0-c2;% new coodinates under the vortex ring frame of reference
        CSY=CSZ0;
        CSX=CSX0;
        RHOL=sqrt((CSX-b)^2+(CSY)^2);
        CSX=RHOL;
        CSY=0;
        if RHOL>a
            dl=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dl=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        CSZ=CSZ0+c1;% new coodinates under the vortex ring frame of reference
        CSY=CSY0;
        CSX=CSX0;
        RHOL=sqrt((CSX+b)^2+(CSY)^2);
        CSX=RHOL;
        CSY=0;
        if RHOL>a
            dlp=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dlp=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        HMT(4*(n1-1)+1,4*((n1+1)-1)+3)=HMT(4*(n1-1)+1,4*((n1+1)-1)+3)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+2,4*((n1+1)-1)+4)=HMT(4*(n1-1)+2,4*((n1+1)-1)+4)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+3,4*((n1+1)-1)+1)=HMT(4*(n1-1)+3,4*((n1+1)-1)+1)*exp(-1i*dl)*exp(-1i*dlp);
        HMT(4*(n1-1)+4,4*((n1+1)-1)+2)=HMT(4*(n1-1)+4,4*((n1+1)-1)+2)*exp(-1i*dl)*exp(-1i*dlp);
    end
end
% the XM phase
for n1=1:(NUM*NUM*NUM3)
    if nx(n1)==1
        n1;
    else
        CSX0=(nx(n1)+nx(n1-1))/2-(NUM+1)/2;
        CSY0=(ny(n1)+ny(n1-1))/2-(NUM+1)/2;
        CSZ0=(nz(n1)+nz(n1-1))/2-(NUM3+1)/2;
        CSZ=-CSY0-c2;% new coodinates under the vortex ring frame of reference
        CSY=CSZ0;
        CSX=CSX0;
        RHOL=sqrt((CSX-b)^2+(CSY)^2);
        CSX=RHOL;
        CSY=0;
        if RHOL>a
            dl=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dl=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        CSZ=CSZ0+c1;% new coodinates under the vortex ring frame of reference
        CSY=CSY0;
        CSX=CSX0;
        RHOL=sqrt((CSX+b)^2+(CSY)^2);
        CSX=RHOL;
        CSY=0;
        if RHOL>a
            dlp=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dlp=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        HMT(4*(n1-1)+1,4*((n1-1)-1)+3)=HMT(4*(n1-1)+1,4*((n1-1)-1)+3)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+2,4*((n1-1)-1)+4)=HMT(4*(n1-1)+2,4*((n1-1)-1)+4)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+3,4*((n1-1)-1)+1)=HMT(4*(n1-1)+3,4*((n1-1)-1)+1)*exp(-1i*dl)*exp(-1i*dlp);
        HMT(4*(n1-1)+4,4*((n1-1)-1)+2)=HMT(4*(n1-1)+4,4*((n1-1)-1)+2)*exp(-1i*dl)*exp(-1i*dlp);
    end
end
% the YP phase
for n1=1:(NUM*NUM*NUM3)
    if ny(n1)==NUM
        n1;
    else% pick up the sites having YP hopping terms
        CSX0=(nx(n1)+nx(n1+NUM))/2-(NUM+1)/2;% the YP hopping connects two sites labelled by n1 and (n1+NUM)
        CSY0=(ny(n1)+ny(n1+NUM))/2-(NUM+1)/2;
        CSZ0=(nz(n1)+nz(n1+NUM))/2-(NUM3+1)/2;% the middle point of the line connecting sites n1 and n1+NUM
        CSZ=-CSY0-c2;% new coodinates under the vortex ring frame of reference
        CSY=CSZ0;
        CSX=CSX0;
        RHOL=sqrt((CSX-b)^2+(CSY)^2);
        CSX=RHOL;% Because the phase is independent of polar angle \phi, we calculate the phase on the \phi=0 plane. 
        CSY=0;
        if RHOL>a
            dl=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dl=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        CSZ=CSZ0+c1;% new coodinates under the vortex ring frame of reference
        CSY=CSY0;
        CSX=CSX0;
        RHOL=sqrt((CSX+b)^2+(CSY)^2);
        CSX=RHOL;
        CSY=0;
        if RHOL>a
            dlp=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dlp=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        HMT(4*(n1-1)+1,4*((n1+NUM)-1)+3)=HMT(4*(n1-1)+1,4*((n1+NUM)-1)+3)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+2,4*((n1+NUM)-1)+4)=HMT(4*(n1-1)+2,4*((n1+NUM)-1)+4)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+3,4*((n1+NUM)-1)+1)=HMT(4*(n1-1)+3,4*((n1+NUM)-1)+1)*exp(-1i*dl)*exp(-1i*dlp);
        HMT(4*(n1-1)+4,4*((n1+NUM)-1)+2)=HMT(4*(n1-1)+4,4*((n1+NUM)-1)+2)*exp(-1i*dl)*exp(-1i*dlp);
    end
end
% the YM phase
for n1=1:(NUM*NUM*NUM3)
    if ny(n1)==1
        n1;
    else% pick up the sites having YP hopping terms
        CSX0=(nx(n1)+nx(n1-NUM))/2-(NUM+1)/2;% the YP hopping connects two sites labelled by n1 and (n1+NUM)
        CSY0=(ny(n1)+ny(n1-NUM))/2-(NUM+1)/2;
        CSZ0=(nz(n1)+nz(n1-NUM))/2-(NUM3+1)/2;% the middle point of the line connecting sites n1 and n1+NUM
        CSZ=-CSY0-c2;% new coodinates under the vortex ring frame of reference
        CSY=CSZ0;
        CSX=CSX0;
        RHOL=sqrt((CSX-b)^2+(CSY)^2);
        CSX=RHOL;% Because the phase is independent of polar angle \phi, we calculate the phase on the \phi=0 plane. 
        CSY=0;
        if RHOL>a
            dl=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dl=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        CSZ=CSZ0+c1;% new coodinates under the vortex ring frame of reference
        CSY=CSY0;
        CSX=CSX0;
        RHOL=sqrt((CSX+b)^2+(CSY)^2);
        CSX=RHOL;
        CSY=0;
        if RHOL>a
            dlp=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dlp=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        HMT(4*(n1-1)+1,4*((n1-NUM)-1)+3)=HMT(4*(n1-1)+1,4*((n1-NUM)-1)+3)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+2,4*((n1-NUM)-1)+4)=HMT(4*(n1-1)+2,4*((n1-NUM)-1)+4)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+3,4*((n1-NUM)-1)+1)=HMT(4*(n1-1)+3,4*((n1-NUM)-1)+1)*exp(-1i*dl)*exp(-1i*dlp);
        HMT(4*(n1-1)+4,4*((n1-NUM)-1)+2)=HMT(4*(n1-1)+4,4*((n1-NUM)-1)+2)*exp(-1i*dl)*exp(-1i*dlp);
    end
end
% the ZP phase
for n1=1:(NUM*NUM*NUM3)
    if nz(n1)==NUM3
        n1;
    else% pick up the sites having ZP hopping terms
        CSX0=(nx(n1)+nx(n1+NUM*NUM))/2-(NUM+1)/2;% the YP hopping connects two sites labelled by n1 and (n1+NUM)
        CSY0=(ny(n1)+ny(n1+NUM*NUM))/2-(NUM+1)/2;
        CSZ0=(nz(n1)+nz(n1+NUM*NUM))/2-(NUM3+1)/2;% the middle point of the line connecting sites n1 and n1+NUM
        CSZ=-CSY0-c2;% new coodinates under the vortex ring frame of reference
        CSY=CSZ0;
        CSX=CSX0;
        RHOL=sqrt((CSX-b)^2+(CSY)^2);
        CSX=RHOL;% Because the phase is independent of polar angle \phi, we calculate the phase on the \phi=0 plane. 
        CSY=0;
        if RHOL>a
            dl=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dl=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        CSZ=CSZ0+c1;% new coodinates under the vortex ring frame of reference
        CSY=CSY0;
        CSX=CSX0;
        RHOL=sqrt((CSX+b)^2+(CSY)^2);
        CSX=RHOL;
        CSY=0;
        if RHOL>a
            dlp=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dlp=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        HMT(4*(n1-1)+1,4*((n1+NUM*NUM)-1)+4)=HMT(4*(n1-1)+1,4*((n1+NUM*NUM)-1)+4)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+2,4*((n1+NUM*NUM)-1)+3)=HMT(4*(n1-1)+2,4*((n1+NUM*NUM)-1)+3)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+3,4*((n1+NUM*NUM)-1)+2)=HMT(4*(n1-1)+3,4*((n1+NUM*NUM)-1)+2)*exp(-1i*dl)*exp(-1i*dlp);
        HMT(4*(n1-1)+4,4*((n1+NUM*NUM)-1)+1)=HMT(4*(n1-1)+4,4*((n1+NUM*NUM)-1)+1)*exp(-1i*dl)*exp(-1i*dlp);
    end
end
% the ZM phase
for n1=1:(NUM*NUM*NUM3)
    if nz(n1)==1
        n1;
    else% pick up the sites having ZP hopping terms
        CSX0=(nx(n1)+nx(n1-NUM*NUM))/2-(NUM+1)/2;% the YP hopping connects two sites labelled by n1 and (n1+NUM)
        CSY0=(ny(n1)+ny(n1-NUM*NUM))/2-(NUM+1)/2;
        CSZ0=(nz(n1)+nz(n1-NUM*NUM))/2-(NUM3+1)/2;% the middle point of the line connecting sites n1 and n1+NUM
        CSZ=-CSY0-c2;% new coodinates under the vortex ring frame of reference
        CSY=CSZ0;
        CSX=CSX0;
        RHOL=sqrt((CSX-b)^2+(CSY)^2);
        CSX=RHOL;% Because the phase is independent of polar angle \phi, we calculate the phase on the \phi=0 plane. 
        CSY=0;
        if RHOL>a
            dl=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dl=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dl=dl+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        CSZ=CSZ0+c1;% new coodinates under the vortex ring frame of reference
        CSY=CSY0;
        CSX=CSX0;
        RHOL=sqrt((CSX+b)^2+(CSY)^2);
        CSX=RHOL;
        CSY=0;
        if RHOL>a
            dlp=PHEA;% for rho>a, we do the integral from A point.
            for n2=1:NIT
                PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
                PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
                PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
            end
        else
            dlp=PHEB;% for rho<a, we do the integral from B point.
            for n2=1:NIT
                PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
                PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
                PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
                RHO=sqrt((PMX)^2+(PMY)^2);
                Z=PMZ;
                k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
                [KK,EK]=ellipke((k)^2);
                ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
                AX=ARHO*PMX/RHO;
                AY=ARHO*PMY/RHO;
                AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
                dlp=dlp+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
            end
        end
        HMT(4*(n1-1)+1,4*((n1-NUM*NUM)-1)+4)=HMT(4*(n1-1)+1,4*((n1-NUM*NUM)-1)+4)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+2,4*((n1-NUM*NUM)-1)+3)=HMT(4*(n1-1)+2,4*((n1-NUM*NUM)-1)+3)*exp(1i*dl)*exp(1i*dlp);
        HMT(4*(n1-1)+3,4*((n1-NUM*NUM)-1)+2)=HMT(4*(n1-1)+3,4*((n1-NUM*NUM)-1)+2)*exp(-1i*dl)*exp(-1i*dlp);
        HMT(4*(n1-1)+4,4*((n1-NUM*NUM)-1)+1)=HMT(4*(n1-1)+4,4*((n1-NUM*NUM)-1)+1)*exp(-1i*dl)*exp(-1i*dlp);
    end
end

% the GD phase
for n1=1:(NUM*NUM*NUM3)
    CSX0=nx(n1)-(NUM+1)/2;
    CSY0=ny(n1)-(NUM+1)/2;
    CSZ0=nz(n1)-(NUM3+1)/2;
    CSZ=-CSY0-c2;% new coodinates under the vortex ring frame of reference
    CSY=CSZ0;
    CSX=CSX0;
    RHOL=sqrt((CSX-b)^2+(CSY)^2);
    CSX=RHOL;
    CSY=0;
    if RHOL>a
        dl=PHEA;% for rho>a, we do the integral from A point.
        for n2=1:NIT
            PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
            PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
            PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
            RHO=sqrt((PMX)^2+(PMY)^2);
            Z=PMZ;
            k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
            [KK,EK]=ellipke((k)^2);
            ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
            AX=ARHO*PMX/RHO;
            AY=ARHO*PMY/RHO;
            AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
            dl=dl+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
        end
    else
        dl=PHEB;% for rho<a, we do the integral from B point.
        for n2=1:NIT
            PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
            PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
            PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
            RHO=sqrt((PMX)^2+(PMY)^2);
            Z=PMZ;
            k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
            [KK,EK]=ellipke((k)^2);
            ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
            AX=ARHO*PMX/RHO;
            AY=ARHO*PMY/RHO;
            AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
            dl=dl+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
        end
    end
    CSZ=CSZ0+c1;% new coodinates under the vortex ring frame of reference
    CSY=CSY0;
    CSX=CSX0;
    RHOL=sqrt((CSX+b)^2+(CSY)^2);
    CSX=RHOL;
    CSY=0;
    if RHOL>a
        dlp=PHEA;% for rho>a, we do the integral from A point.
        for n2=1:NIT
            PMX=PAX+(CSX-PAX)*(n2-1)/NIT;
            PMY=PAY+(CSY-PAY)*(n2-1)/NIT;
            PMZ=PAZ+(CSZ-PAZ)*(n2-1)/NIT;
            RHO=sqrt((PMX)^2+(PMY)^2);
            Z=PMZ;
            k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
            [KK,EK]=ellipke((k)^2);
            ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
            AX=ARHO*PMX/RHO;
            AY=ARHO*PMY/RHO;
            AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
            dlp=dlp+AX*(CSX-PAX)/NIT+AY*(CSY-PAY)/NIT+AZ*(CSZ-PAZ)/NIT;
        end
    else
        dlp=PHEB;% for rho<a, we do the integral from B point.
        for n2=1:NIT
            PMX=PBX+(CSX-PBX)*(n2-1)/NIT;
            PMY=PBY+(CSY-PBY)*(n2-1)/NIT;
            PMZ=PBZ+(CSZ-PBZ)*(n2-1)/NIT;
            RHO=sqrt((PMX)^2+(PMY)^2);
            Z=PMZ;
            k=2*sqrt((a*RHO)/((a+RHO)^2+(Z)^2));% a 
            [KK,EK]=ellipke((k)^2);
            ARHO=(Z/(RHO*sqrt((a+RHO)^2+(Z)^2)))*(((a^2+(RHO)^2+(Z)^2)/((a-RHO)^2+(Z)^2))*EK-KK);
            AX=ARHO*PMX/RHO;
            AY=ARHO*PMY/RHO;
            AZ=(1/sqrt((a+RHO)^2+(Z)^2))*(((a^2-(RHO)^2-(Z)^2)/((a-RHO)^2+(Z)^2))*EK+KK);
            dlp=dlp+AX*(CSX-PBX)/NIT+AY*(CSY-PBY)/NIT+AZ*(CSZ-PBZ)/NIT;
        end
    end
    HMT(4*(n1-1)+1,4*(n1-1)+4)=HMT(4*(n1-1)+1,4*(n1-1)+4)+DLTS*exp(1i*dlt)*exp(1i*dl)*exp(1i*dlp);
    HMT(4*(n1-1)+2,4*(n1-1)+3)=HMT(4*(n1-1)+2,4*(n1-1)+3)-DLTS*exp(1i*dlt)*exp(1i*dl)*exp(1i*dlp);
    HMT(4*(n1-1)+3,4*(n1-1)+2)=HMT(4*(n1-1)+3,4*(n1-1)+2)-DLTS*exp(-1i*dlt)*exp(-1i*dl)*exp(-1i*dlp);
    HMT(4*(n1-1)+4,4*(n1-1)+1)=HMT(4*(n1-1)+4,4*(n1-1)+1)+DLTS*exp(-1i*dlt)*exp(-1i*dl)*exp(-1i*dlp);
end

% diagonalization of HMT
[VH,DH]=eig(HMT);
DE=zeros(4*NUM*NUM*NUM3,1);
for lj=1:4*NUM*NUM*NUM3
    DE(lj)=DH(lj,lj);
end

% plot the vortex ring bound states
% the density of the target states
WFA=zeros(NUM*NUM*NUM3,1);
LLL=VH(:,2*NUM*NUM*NUM3+1).*conj(VH(:,2*NUM*NUM*NUM3+1));% choose the target states
% LLL=VH(:,ZMS(1)).*conj(VH(:,ZMS(1)))+VH(:,ZMS(2)).*conj(VH(:,ZMS(2)))+VH(:,ZMS(3)).*conj(VH(:,ZMS(3)))+VH(:,ZMS(4)).*conj(VH(:,ZMS(4)))+VH(:,ZMS(5)).*conj(VH(:,ZMS(5)))+VH(:,ZMS(6)).*conj(VH(:,ZMS(6)))+VH(:,ZMS(7)).*conj(VH(:,ZMS(7)))+VH(:,ZMS(8)).*conj(VH(:,ZMS(8)));
for lst=1:NUM*NUM*NUM3
    lsh=0;
    for lsj=1:4
        lsh=lsh+LLL(4*(lst-1)+lsj);
    end
    WFA(lst)=lsh;
end
%plot the 3D density
%design the colormap
map = [0           0         0
    0.0417         0         0
    0.0833         0         0
    0.1250         0         0
    0.1667         0         0
    0.2083         0         0
    0.2500         0         0
    0.2917         0         0
    0.3333         0         0
    0.3750         0         0
    0.4167         0         0
    0.4583         0         0
    0.5000         0         0
    0.5417         0         0
    0.5833         0         0
    0.6250         0         0
    0.6667         0         0
    0.7083         0         0
    0.7500         0         0
    0.7917         0         0
    0.8333         0         0
    0.8750         0         0
    0.9167         0         0
    0.9583         0         0
    1.0000         0         0
    1.0000    0.0417         0
    1.0000    0.0833         0
    1.0000    0.1250         0
    1.0000    0.1667         0
    1.0000    0.2083         0
    1.0000    0.2500         0
    1.0000    0.2917         0
    1.0000    0.3333         0
    1.0000    0.3750         0
    1.0000    0.4167         0
    1.0000    0.4583         0
    1.0000    0.5000         0
    1.0000    0.5417         0
    1.0000    0.5833         0
    1.0000    0.6250         0
    1.0000    0.6667         0
    1.0000    0.7083         0
    1.0000    0.7500         0
    1.0000    0.7917         0
    1.0000    0.8333         0
    1.0000    0.8750         0
    1.0000    0.9167         0
    1.0000    0.9583         0
    1.0000    1.0000         0
    1.0000    1.0000    0.0625
    1.0000    1.0000    0.1250
    1.0000    1.0000    0.1875
    1.0000    1.0000    0.2500
    1.0000    1.0000    0.3125
    1.0000    1.0000    0.3750];
s=30;%size of the circle
scatter3(nx-(NUM+1)/2,ny-(NUM+1)/2,nz-(NUM3+1)/2,s,WFA,'filled')
xlabel('x');
ylabel('y');
zlabel('z');
colormap(map)
colorbar

% plot the spectra
x=(2*NUM*NUM*NUM3-NLT+1):(2*NUM*NUM*NUM3+NLT);
y=DE(x);
scatter(x,y)
