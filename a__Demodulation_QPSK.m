function [data] = a__Demodulation_QPSK(Zn, Point_con)
ri = genqamdemod(Zn,Point_con);
data = de2bi(ri',2,'left-msb');
data = [data(:,1)', data(:,2)'];

end

