function dudt = oderhsepsilon(t,u,rp,ip);

global dn ds beta chi0 alpha0 eta gamma kappa pchi palpha x y 

uv = reshape(u,ip(1),ip(2)+1);
u = uv(1:ip(1),1:ip(2));
v = uv(1:ip(1),ip(2)+1);
rho = rp(4)*sum(u,2);

% spatial diffusion+chemotaxis of cells

v_x = repmat(diff(v),1,ip(2));

%chi = chi0*ones(ip(1),ip(2));
chi = repmat(chi0*(pchi+1)*((y).^pchi),ip(1),1);
%chi = repmat(chi0*(pchi+1)*((1-y).^pchi),ip(1),1);
chimid = 0.5*(chi(1:ip(1)-1,:)+chi(2:ip(1),:));

fu = zeros(ip(1),ip(2),4);
fu(1:ip(1)-1,1:ip(2),1) = -dn.*diff(u)./rp(3)+chimid.*(max(v_x,zeros(ip(1)-1,ip(2))).*u(1:ip(1)-1,:)+min(v_x,zeros(ip(1)-1,ip(2))).*u(2:ip(1),:))/rp(3);
fu(2:ip(1),1:ip(2),2)   = fu(1:ip(1)-1,1:ip(2),1);

fu(1:ip(1),1:ip(2)-1,3) = -beta.*diff(u,1,2)./rp(4);
fu(1:ip(1),2:ip(2),4)   = fu(1:ip(1),1:ip(2)-1,3);
dflux = (rp(4).*(fu(:,:,2)-fu(:,:,1)))./(rp(3).*rp(4))+(rp(3).*(fu(:,:,4)-fu(:,:,3)))./(rp(3).*rp(4));

% cell proliferation kinetics

kinetics = 0;
%kinetics = gamma*u.*(ones(ip(1),ip(2))-repmat(rho,1,ip(2))/kappa);

dudt(1:ip(1),1:ip(2)) = dflux+kinetics;

% spatial diffusion of chemical
fv = zeros(ip(1),2);
fv(2:ip(1),2) = -ds.*diff(v)./rp(3);
fv(1:ip(1)-1,1) = fv(2:ip(1),2);
dfluxv = (fv(:,2)-fv(:,1))./rp(3);

dudt(1:ip(1),ip(2)+1) = dfluxv + alpha0*(palpha+1)*rp(4)*(sum(u.*(y.^palpha),2)) - eta*v;

dudt = reshape(dudt,ip(1)*(ip(2)+1),1);


