clear all;
%close all;
 L=50;
PA=1;
PB=1;
SNR_dB      = 0:5:30; % in dB
SNR         = db2pow(SNR_dB);
gamma_th_dB=7;
gamma_th_lin = db2pow(gamma_th_dB);
sigmaA_sq=1; sigmaB_sq=1;
omega_d=1; omega_I=1;
%m=1; 
N=4;
format long
m =[1 2 ];
plotStyle={'g*-','m*-' 'k*-'};
for jj =1:length(m)
% kA_sq = db2pow(-15);
% kB_sq = db2pow(-15);
S1=0; S2=0;
kA_sq = 10^(-2);
kB_sq = 10^(-4);
rho= SNR.*(PA./(kB_sq *PB + sigmaB_sq));
a1=(N+1)*gamma( m(jj)+1/2)^4 -(m(jj)^2)*gamma(m(jj))^4;
a2= (m(jj)^2)*gamma(m(jj))^4- gamma( m(jj)+1/2)^4;
a=a1/a2
b1=m(jj)*omega_I*(gamma( m(jj)+1)^2 *gamma(m(jj))^2-gamma( m(jj)+1/2)^4);
b2=gamma( m(jj)+1/2)^2 * gamma( m(jj)+1)^2;
b=b1/b2
a20=m(jj)/omega_d;
ao=a20./rho;
a3=(a-1)/2;
c=1./(b*sqrt(rho));
D1=m(jj)^m(jj)./(rho.^((a+1)/2)*b^(a+1)*gamma(a+1)*a20^m(jj) * gamma(m(jj))* omega_d^m(jj));
for n=0:L
      t=m(jj)+n;
      D3=((-1)^n *ao.^t)/(factorial(n)*t);
      S1=0;
  for k=0:t
      a5=a3+k;
       D2=(-1)^k*nchoosek(t,k)*gamma_th_lin^(t-k);
   g1=2*(a5+1);
   g2=c*sqrt(gamma_th_lin);
   D4 = (gammainc(g1,g2,'lower') + gammainc(g1,g2,'upper'))./(c.^g1);
   D5=D2.*D4;
   S1=S1+D5;
  end
  D6=D3.*S1;
  S2=S2+D6;
end
  
Pout=D1.*S2
figure(1)
semilogy(SNR_dB,Pout, 'o-','LineWidth',2); hold on
grid on
end
title('Outage probabilty Vs SNR');
xlabel('SNR(dB)');
ylabel('Outage probability');
legendInfo{jj} = ['m = ' num2str(m(jj))];
%legend(legendInfo)
legend('m = 1', 'm = 2','m = 3');




