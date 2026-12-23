function obj = Objective(...
    X,Y,W,Z,A,B,...
    alpha,beta,gamma,lambda)

term1 = norm(W'*X-Y,'fro')^2;

Dist1 = EuDist2((W'*X)',Z');

term2 = alpha*sum(sum(A.*Dist1'));

Dist2 = EuDist2(Y',Z');

term3 = beta*sum(sum(B.*Dist2'));

term4 = gamma*norm(A-B,'fro')^2;

term5 = lambda*sum(...
    sqrt(sum(W.^2,2)));

obj = term1 ...
    + term2 ...
    + term3 ...
    + term4 ...
    + term5;

end