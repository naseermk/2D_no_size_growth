function [coords] = initCubicGrid_2d(nPart,initial_radius)

% Initialize with zeroes
coords = zeros(2,nPart);


 radius_bound=initial_radius;

 %index = [-5,-5]';

 for part=1:round(nPart)
      
         theta= 2*pi*rand; 
         radius_cell=radius_bound*rand;
         coords(:,part) = [radius_cell*cos(theta),radius_cell*sin(theta)]'; 
                
 end
 

                                                        
end
