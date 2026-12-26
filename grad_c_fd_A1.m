function g = grad_c_fd_A1 (x, h)

    x=x(:);
    n=length(x);
    phi = @(a,b) 0.5 * (a-(b.^2)/10).^2;
    psi = @(a,b) 0.5 * (b-(a.^2)/10).^2;
    
    A=x(1:end-1);
    B=x(2:end);
    
    %% C-FD
    dA = (phi(A+h, B) - phi(A-h,B))/(2*h);
    dB = (phi(A, B+h) - phi(A,B-h))/(2*h);

    C1 = (psi(A(1)+h, B(end))-psi(A(1)-h,B(end)))/(2*h);
    Cn = (psi(A(1), B(end)+h)-psi(A(1),B(end)-h))/(2*h);


    VA = [dA;0];
    VB = [0;dB];
    VC = zeros(n,1);
    VC(1)=C1;
    VC(n)=Cn;
    
    g=VA+VB+VC;
end
