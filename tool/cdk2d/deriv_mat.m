      function[d] =  deriv_mat(x)
%
%     Compute the interpolation matrix from x to x
%
      
      n = length(x);
      x = x(:);

%     The alpha_i's, a(i) = 1/prod_{j~=i}(x(i)-x(j)), formed in LOG space with
%     their COMMON scale removed: only the ratio a(j)/a(i) enters d below, so any
%     uniform factor cancels exactly.  Accumulating the product directly instead
%     drives it into the denormals as n grows -- on GLL nodes it reaches ~1e-250
%     by n ~ 850 (already costing several digits) and underflows to 0 by n ~ 880,
%     which makes a(i) = Inf and every d(i,j) = Inf/Inf = NaN.
      logp = zeros(n,1);            % log|prod|, up to the common shift below
      sgn  = ones(n,1);             % sign(prod)
      for i=1:n
        dx      = x(i) - x([1:(i-1), (i+1):n]);
        logp(i) = sum(log(abs(dx)));
        sgn(i)  = prod(sign(dx));
      end
      logp = logp - mean(logp);     % the common factor cancels in a(j)/a(i)
      a    = sgn ./ exp(logp);

      d = zeros(n,n);
      for j=1:n; for i=1:n;
         if i~=j; d(i,j) = a(j)/( a(i)*(x(i)-x(j)));end;
      end;end;

      for i=1:n; d(i,i)=0; d(i,i)=-sum(d(i,:)); end;
