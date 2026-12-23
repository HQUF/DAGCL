function x = EProjSimplex_new(v)

n = length(v);

v0 = v - mean(v) + 1/n;

vmin = min(v0);

if vmin >= 0
    x = v0;
    return;
end

lambda_m = 0;

f = 1;

while abs(f) > 1e-10

    x = max(v0-lambda_m,0);

    f = sum(x)-1;

    g = -sum(x>0);

    lambda_m = lambda_m - f/g;

end

x = max(v0-lambda_m,0);

end