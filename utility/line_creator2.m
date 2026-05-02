function lines = line_creator2(normcord)
    % one line per column
    %  row 1 theta
    %  row 2 rho
    % project corner points to image plane
    % p = vs.camera.project(vs.P, 'pose', T);
    % if nargin > 2
    %     p = homtrans(scale, p);
    % end
    p = normcord';
    Npoint = size(p  , 2);
    % compute lines and their slope and intercept
    k = 0;
    for i=1:2:Npoint
        k = k+1;
        theta = atan2(p(2,i+1)-p(2,i), p(1,i)-p(1,i+1));
        rho = sin(theta)*p(1,i) + cos(theta)*p(2,i);
        lines(1,k) = theta; lines(2,k) = rho;
        
    end
end