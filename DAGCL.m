function [rank] = DAGCL(X,Y,m,alpha,beta,gamma,lambda,maxIter)

[d,n] = size(X);
[c,~] = size(Y);

%% initialization

idx = randperm(n,m);

Z = Y(:,idx);

A = rand(m,n);
A = A./sum(A,1);

B = rand(m,n);
B = B./sum(B,1);

W = rand(d,c);

obj = [];

for iter = 1:maxIter

    %% ========= Update U ==========
    rowNorm = sqrt(sum(W.^2,2)+eps);
    U = diag(1./(2*rowNorm));

    %% ========= Update W ==========
    DA = diag(sum(A,1));

    Left = X*X' ...
        + alpha*X*DA*X' ...
        + lambda*U;

    Right = X*Y' ...
        + alpha*X*A'*Z';

    W = Left\Right;

    %% ========= Update Z ==========
    WX = W'*X;

    num = alpha*WX*A' ...
        + beta*Y*B';

    den = alpha*sum(A,2) ...
        + beta*sum(B,2);

    Z = num./(ones(c,1)*den');

    %% ========= Update A ==========
    Dist1 = EuDist2(WX',Z');
    Dist11=Dist1';
    for i=1:n

        ai = B(:,i) ...
            - alpha/(2*gamma)*Dist11(:,i);

        A(:,i) = EProjSimplex_new(ai);

    end

    %% ========= Update B ==========
    Dist2 = EuDist2(Y',Z');
    Dist22=Dist2';
    for i=1:n

        bi = A(:,i) ...
            - beta/(2*gamma)*Dist22(:,i);

        B(:,i) = EProjSimplex_new(bi);

    end

    %% objective
    obj(iter)=Objective(...
        X,Y,W,Z,A,B,...
        alpha,beta,gamma,lambda);

    % fprintf('Iter=%d Obj=%f\n',...
    %     iter,obj(iter));

    if iter>2

        if abs(obj(iter)-obj(iter-1))...
                /obj(iter-1)<1e-5

            break

        end

    end

end
[~, rank] = sort(sum(W.*W, 2), 'descend');
end