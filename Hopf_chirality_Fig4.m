function HopfFig4
m=1; mu=1.5/m; DLT=0.8;
NUM=44; NUM3=34; a=10; b=a/2; c1=0; c2=0; M=1117;
sz=[NUM NUM NUM3]; n=prod(sz); id=reshape(1:n,sz);
[x,y,z]=ndgrid((1:NUM)-(NUM+1)/2,(1:NUM)-(NUM+1)/2,...
    (1:NUM3)-(NUM3+1)/2);
r=[x(:) y(:) z(:)];
X=[0 1;1 0]; Y=[0 -1i;1i 0]; Z=diag([1 -1]);
tz=kron(Z,eye(2));
D={Z,1i*eye(2),-X};
H=kron(speye(n),sparse((3/m-mu)*tz));
for j=1:3
    fprintf('Bond direction %d\n',j);
    dst=circshift(id,-1,j); dst=dst(:);
    k=find(dst>id(:)); % exclude wrap bonds from phase calculation
    q=r(k,:); q(:,j)=q(:,j)+0.5;
    t=zeros(n,1);
    t(k)=phaseRing(hypot(q(:,1)+b,q(:,2)),q(:,3)+c1,a,M) ...
        +phaseRing(hypot(q(:,1)-b,q(:,3)),-q(:,2)-c2,a,M);
    S=sparse(id(:),dst,ones(n,1),n,n);
    T=sparse(id(:),dst,exp(1i*t),n,n);
    B=zeros(4); B(1:2,3:4)=DLT/(2i)*D{j};
    F=kron(S,sparse(-tz/(2*m)))+kron(T,sparse(B)) ...
        -kron(conj(T),sparse(B'));
    H=H+F+F';
end
R=id(:,end:-1:1,end:-1:1);
G=kron(sparse(id(:),R(:),ones(n,1),n,n),sparse(kron(Y,Z)));
assert(norm(H-H','fro')<1e-10);
err=norm(G*H+H*G,'fro')/norm(H,'fro');
fprintf('Chiral symmetry error %.3g\n',err); assert(err<1e-10);

% H in a real Majorana basis is i*A, A real skew symmetric.
j=reshape(1:4*n,4,n); j=j(1:2,:); j=j(:);
h=real(H(j,j)); d=H(j,j+2);
A=[imag(d),h-real(d);-h-real(d),-imag(d)];