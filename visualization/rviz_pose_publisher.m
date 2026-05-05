function [] = rviz_pose_publisher(TrajPub, g_cell)


    global PosesArray
    
    % feat_sub = rossubscriber("/feat", "std_msgs/Float32MultiArray");
    % image_pub = rospublisher('/image_topic', 'sensor_msgs/Image');
    % feat_sub = rossubscriber("/feat", "std_msgs/Float32MultiArray", @feat_callback);
    % TrajPub1 = rospublisher("QuadTraj", "nav_msgs/Path");
    % TFPub = rospublisher('/tf_static', 'tf2_msgs/TFMessage');
    % MarkerArrayPub = rospublisher('/visualization_marker_array', 'visualization_msgs/MarkerArray');

    PathMsg = rosmessage("nav_msgs/Path");
    PathMsg.Header.FrameId = "world";
    PoseMsg = rosmessage("geometry_msgs/PoseStamped");
    PoseMsg.Header.FrameId = "world";
    PoseMsg.Pose.Position.X = g_cell{end}(1,4);
    PoseMsg.Pose.Position.Y = g_cell{end}(2,4);
    PoseMsg.Pose.Position.Z = g_cell{end}(3,4);
    PoseMsg.Pose.Orientation.X = 0;
    PoseMsg.Pose.Orientation.Y = 0;
    PoseMsg.Pose.Orientation.Z = 0;
    PoseMsg.Pose.Orientation.W = 1;
    PosesArray = [PosesArray, PoseMsg];
    PathMsg.Poses = PosesArray;
    send(TrajPub, PathMsg);



end

