


function acms_visulization(g_cell)
    n_l = 11;
    n_r = 20;   
    Xpatch  = zeros(n_r,n_l);
    Ypatch  = zeros(n_r,n_l);
    Zpatch  = zeros(n_r,n_l);
    i_patch = 1;
    
    r     = 0.1;
    
    theta = linspace(0,2*pi,n_r);
    x     = r*cos(theta);
    y     = r*sin(theta);
    z     = zeros(1,n_r);
    pos   = [x;y;z;ones(1,n_r)];
    
    
    pos_here = g_cell{4}*pos;
    x_here   = pos_here(1,:);
    y_here   = pos_here(2,:);
    z_here   = pos_here(3,:);
    
    Xpatch(:,i_patch) = x_here';
    Ypatch(:,i_patch) = y_here';
    Zpatch(:,i_patch) = z_here';
    i_patch           = i_patch+1;
    
    x_pre = x_here;
    y_pre = y_here;
    z_pre = z_here;
    
    for ii=4:n_l-1 %for each of the circular cross sections we have nr (angle divisions) x, y, and z
    
        theta = linspace(0,2*pi,n_r);
        x     = r*cos(theta);
        y     = r*sin(theta);
        z     = zeros(1,n_r);
        pos   = [x;y;z;ones(1,n_r)];
    
        g_here        = g_cell{ii};   %finsinf the center of each of the cross sections using the exp map and strain at that point
    
        pos_here = g_here*pos; %transforming the local points on the circumference to the global coordinate frame
        x_here   = pos_here(1,:);
        y_here   = pos_here(2,:);
        z_here   = pos_here(3,:);
    
           % each column is a point in the patch and the surface
           % will connect all of the points
        for jj=1:n_r-1
    
            Xpatch(1:5,i_patch)   = [x_pre(jj) x_here(jj) x_here(jj+1) x_pre(jj+1) x_pre(jj)]';
            Xpatch(6:end,i_patch) = x_pre(jj)*ones(n_r-5,1);
            Ypatch(1:5,i_patch)   = [y_pre(jj) y_here(jj) y_here(jj+1) y_pre(jj+1) y_pre(jj)]';
            Ypatch(6:end,i_patch) = y_pre(jj)*ones(n_r-5,1);
            Zpatch(1:5,i_patch)   = [z_pre(jj) z_here(jj) z_here(jj+1) z_pre(jj+1) z_pre(jj)]';
            Zpatch(6:end,i_patch) = z_pre(jj)*ones(n_r-5,1);
            i_patch = i_patch+1;
    
        end
        x_pre    = x_here;
        y_pre    = y_here;
        z_pre    = z_here;
        
    end
    
    Xpatch(:,i_patch) = x_here';
    Ypatch(:,i_patch) = y_here';
    Zpatch(:,i_patch) = z_here';
    
    color = 'blue';
    patch(Xpatch,Ypatch,Zpatch,color,'EdgeColor','red');
  % Set the 3D view using azimuth and elevation
    
    % drawnow

end
