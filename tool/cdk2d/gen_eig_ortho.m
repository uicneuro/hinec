function [S,d]=gen_eig_ortho(A,B)

[S,D]=eig(A,B); d=diag(D);

[d,ind]=sort(d); S=S(:,ind);

n=length(d);

for k=1:n
    for j=1:k-1
        beta = S(:,k)'*B*S(:,j);
        S(:,k) = S(:,k) - beta*S(:,j);
    end

    beta = S(:,k)'*B*S(:,k);
    S(:,k) = S(:,k)/sqrt(beta);
end

d=diag(d); d=sparse(d);
