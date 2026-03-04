function [si,Bit_data_NU,Point_con] = a__Modulation_QPSK(Ns1)

%=====================QPSK Modulation=========================
aIQ = 1/sqrt(2);  
Point_con = [aIQ+1i*aIQ  aIQ-1i*aIQ  -aIQ+1i*aIQ  -aIQ-1i*aIQ];
Bit_data_NU = randsrc(1,Ns1*2,[0,1]);
qamdata = bi2de(reshape(Bit_data_NU,Ns1,2),'left-msb')';
si = genqammod(qamdata, Point_con);                                     

end

