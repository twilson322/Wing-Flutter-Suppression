function controller = scheduledController(designs, speed)
%SCHEDULEDCONTROLLER The controller used at airspeed speed: every matrix interpolated linearly
%   between the two nearest designs. All designs share the same state, so interpolating them is
%   meaningful. Outside the designed range the nearest design is used.
speeds = [designs.speed];
speed = min(max(speed, speeds(1)), speeds(end));
upper = max(2, min(numel(speeds), find(speeds >= speed, 1)));
if numel(speeds) == 1
    controller = designs;
    return
end
share = (speed - speeds(upper - 1)) / (speeds(upper) - speeds(upper - 1));
controller = struct();
for name = {'A', 'B', 'C', 'D', 'K', 'L'}
    controller.(name{1}) = (1 - share) * designs(upper - 1).(name{1}) + ...
        share * designs(upper).(name{1});
end
controller.speed = speed;
end
