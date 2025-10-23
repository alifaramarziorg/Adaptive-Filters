function [W,E] = vlms(x, d,mu_max,mu_min,p, nord, A_in)
E = [];
W = A_in;
mu = 0.3*ones(nord,1);
g = rand(nord,1);



for i=1:length(x)-nord
    u = x(i:i+nord-1);
    u = flip(u);
    y = W'*u;
    e = d(i+nord-1)-y ;
    E = [E ,e];
    post_sign = sign(g);
    g = e*u;
    new_sign = sign(g);
    for j = 1:nord
        
        if post_sign(j) == new_sign(j)
            mu(j) = mu(j)*p;
        else
            mu(j) = mu(j)/p;
        end
        
        if mu(j) >= mu_max
            mu(j) = mu_max;
        end

        if mu(j) <= mu_min
            mu(j) = mu_min;
        end
        W(j) = W(j)+ mu(j)*g(j);
        
    end
    
end



end