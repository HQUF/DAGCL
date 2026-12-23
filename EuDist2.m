function D = EuDist2(A,B)

AA = sum(A.^2,2);

BB = sum(B.^2,2);

D = bsxfun(@plus,AA,BB') ...
    - 2*A*B';

D = max(D,0);

end