import ij.*;
import ij.gui.*;
import ij.io.*;
import ij.plugin.PlugIn;
import ij.plugin.filter.ThresholdToSelection;
import ij.process.*;
import java.awt.*;
import java.awt.event.*;
import javax.swing.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import java.util.regex.*;
import java.awt.image.IndexColorModel;

public class Glomerulus_Editor implements PlugIn {
 static final String[] atlasNames=("Background D DA1 DA2 DA3 DA4l DA4m DC1 DC2 DC3 DC4 DL1 DL2d DL2v DL3 DL4 DL5 DM1 DM2 DM3 DM4 DM5 DM6 DP1l DP1m V VA1d VA1v VA2 VA3 VA4 VA5 VA6 VA7l VA7m VC1 VC2 VC3 VC4 VC5 VL1 VL2a VL2p VM1 VM2 VM3 VM4 VM5d VM5v VM6 VM7d VM7v VP1d VP1l VP1m VP2 VP3 VP4 VP5").split(" ");
 int w,h,n;
 ImagePlus raw,labels;
 String id;
 Path dir;
 Color[] colors=new Color[256];
 String[] names=new String[256];
 int[] ids;
 boolean atlas=false;
 int targetID(){return ids[target.getSelectedIndex()];}
 int neighborID(){int k=other.getSelectedIndex();return k<2?k-1:ids[k-2];}
 JFrame frame;
 JComboBox<String> target,other,mode;
 JSpinner radius;
 JCheckBox show,named;
 JLabel status;
 StackWindow win;
 boolean dirty;
 static class Change {
  int z;byte[] before,after;Change next;
  Change(int z,byte[] b,byte[] a){this.z=z;before=b;after=a;}
 }
 Deque<Change> undo=new ArrayDeque<>(),redo=new ArrayDeque<>();
 byte[] plane(int z){return (byte[])labels.getStack().getPixels(z);}
 static int adjacent(int p,int j,int w,int size){
  switch(j){case 0:return p%w==0?-1:p-1;case 1:return p%w==w-1?-1:p+1;case 2:return p<w?-1:p-w;default:return p+w>=size?-1:p+w;}
 }
 // pair = -1 for automatic, 0 for explicit background, positive for a locked pair.
 // Recompute from the original slice for the entire drag, independent of event timing.
 static byte[] transfer(byte[] src,int w,BitSet stroke,int t,int pair,boolean give){
  byte[] a=src.clone();
  if(t<=0||pair==t)return a;
  boolean auto=give&&pair<0;
  int[] q=auto?new int[stroke.cardinality()]:null;
  int end=0;
  for(int p=stroke.nextSetBit(0);p>=0;p=stroke.nextSetBit(p+1)){
   int old=src[p]&255;
   if(!give){if(old==0||pair<0||old==pair)a[p]=(byte)t;continue;}
   if(old!=t)continue;
   if(!auto){a[p]=(byte)pair;continue;}
   for(int j=0;j<4;j++){
    int v=adjacent(p,j,w,src.length);
    if(v>=0&&src[v]!=0&&(src[v]&255)!=t){a[p]=src[v];q[end++]=p;break;}
   }
  }
  // Multi-source fill. Only traverse painted target pixels connected to a neighbor.
  for(int k=0;k<end;k++)for(int j=0;j<4;j++){
   int v=adjacent(q[k],j,w,src.length);
   if(v>=0&&stroke.get(v)&&(a[v]&255)==t){a[v]=a[q[k]];q[end++]=v;}
  }
  return a;
 }
 void init(ImagePlus image,ImagePlus mask){
  if(mask==null||image==null)throw new IllegalArgumentException("Cannot open one of the two TIFFs.");
  if(image.getBitDepth()==24)throw new IllegalArgumentException("Use a single grayscale fluorescence channel.");
  labels=mask;raw=image;w=mask.getWidth();h=mask.getHeight();n=mask.getStackSize();
  if(mask.getBitDepth()!=8||n<2||mask.getNChannels()!=1||mask.getNFrames()!=1||image==null||image.getWidth()!=w||image.getHeight()!=h||image.getStackSize()!=n||image.getNChannels()!=1||image.getNFrames()!=1)throw new IllegalArgumentException("Use a matching raw stack and an 8-bit labels TIFF.");
  BitSet seen=new BitSet();
  for(int z=1;z<=n;z++)for(byte b:plane(z))seen.set(b&255);
  seen.clear(0);
  if(seen.isEmpty())throw new IllegalArgumentException("The mask has no nonzero labels.");
  if(atlas&&seen.length()>atlasNames.length)throw new IllegalArgumentException("Labels above 58 require numeric mode.");
  if(atlas)seen.set(1,atlasNames.length);
  ids=seen.stream().toArray();
  IndexColorModel lut=(IndexColorModel)mask.getProcessor().getColorModel();
  for(int i:ids){
   names[i]=atlas?atlasNames[i]:"ID_"+i;
   colors[i]=mask.getProcessor().isColorLut()?new Color(lut.getRGB(i)):Color.getHSBColor((i*.618034f)%1f,.75f,1f);
  }
 }
 static String sample(Path file){
  String name=file.getFileName().toString();
  if(!name.matches("(?i).+\\.tiff?"))throw new IllegalArgumentException("Select a filled label TIFF.");
  String stem=name.replaceFirst("(?i)\\.tiff?$","");
  return stem.replaceFirst("(?i)^labels_(?=.)","");
 }
 static Path suggest(Path file,String sample){
  if(!sample.matches("[0-9]+")||!file.getFileName().toString().matches("(?i)labels_[0-9]+\\.tiff?"))return null;
  for(Path p=file.toAbsolutePath().getParent();p!=null;p=p.getParent()){
   Path test=p.resolve("raw images").resolve("landmark_glom").resolve("IS"+sample+"_lm_glom.tif");
   if(Files.isRegularFile(test))return test;
  }
  return null;
 }
 static boolean atlasTable(Path csv){
  // Only suggest the atlas if all IDs and names match our own CSV layout.
  try(BufferedReader in=Files.newBufferedReader(csv)){
   if(!in.readLine().startsWith("id,name,"))return false;
   for(int i=1;i<atlasNames.length;i++)
    if(!in.readLine().startsWith(i+","+atlasNames[i]+","))return false;
   return in.readLine()==null;
  }catch(Exception e){return false;}
 }
 void load(Path file,Path rawFile,boolean useAtlas)throws IOException{
  file=file.toAbsolutePath();dir=file.getParent();id=sample(file);
  if(!Files.isRegularFile(rawFile)||Files.isSameFile(file,rawFile))
   throw new IOException("Select a separate raw fluorescence TIFF.");
  atlas=useAtlas;
  init(IJ.openImage(rawFile.toString()),IJ.openImage(file.toString()));
 }
 public void run(String arg){
  OpenDialog d=new OpenDialog("Choose a filled 8-bit label TIFF",null);
  if(d.getPath()==null)return;
  try{
   Path file=Paths.get(d.getPath()).toAbsolutePath();
   String key=sample(file);
   Path hint=suggest(file,key);
   GenericDialog gd=new GenericDialog("Pair the label mask with a raw stack");
   gd.addMessage("Mask: "+file.getFileName()+"\nCheck the specimen and Z order. Both stacks must already be aligned.");
   gd.addFileField("Raw fluorescence TIFF",hint==null?"":hint.toString(),42);
   gd.addCheckbox("Use the 58 HemibrainR glomerulus names",atlasTable(file.resolveSibling("centroids_"+key+".csv")));
   gd.addMessage("Leave unchecked for numeric labels (1 to 255). Zero is background.");
   gd.showDialog();if(gd.wasCanceled())return;
   load(file,Paths.get(gd.getNextString()),gd.getNextBoolean());
   EventQueue.invokeLater(()->open());
  }catch(Exception e){IJ.handleException(e);}
 }
 Roi outline(byte[] a,int i,int z){
  ByteProcessor ip=new ByteProcessor(w,h,a,null);
  ip.setThreshold(i,i,ImageProcessor.NO_LUT_UPDATE);
  Roi roi=new ThresholdToSelection().convert(ip);
  if(roi!=null){roi.setName(names[i]);roi.setPosition(z);roi.setStrokeColor(colors[i]);}
  return roi;
 }
 // Draw from the unannotated ImagePlus image. No second stack or ROI Manager
 // overlay is created. Only the selected ID contributes edges to this view.
 JFrame reference;
 ReferencePanel view;
 JCheckBox showReference,referenceOutline;
 class ReferencePanel extends JPanel {
  int slice=-1,selected=-1;
  Rectangle viewport=new Rectangle();
  double zoom=-1;
  java.awt.geom.Path2D.Float edge;
  ReferencePanel(){
   setBackground(Color.BLACK);
   setToolTipText("Read-only fluorescence. Scroll to change Z. Zoom and pan in the editor.");
   addMouseWheelListener(e->{
    if(((Canvas)win.getCanvas()).stroke!=null)return;
    int z=Math.max(1,Math.min(n,raw.getCurrentSlice()+e.getWheelRotation()));
    raw.setSlice(z);raw.draw();sync(false);
   });
  }
  void sync(boolean immediate){
   if(!reference.isShowing()||raw.getCanvas()==null)return;
   int z=raw.getCurrentSlice(),t=targetID();
   if(z!=slice||t!=selected||edge==null){
    slice=z;selected=t;edge=targetEdges(plane(z),t);
    String title="Reference   •   "+id+"   •   "+names[t]+"   •   Z "+z+"/"+n;
    if(edge.getCurrentPoint()==null)title+="   •   absent";
    if(!title.equals(reference.getTitle()))reference.setTitle(title);
   }
   ImageCanvas canvas=raw.getCanvas();
   viewport=new Rectangle(canvas.getSrcRect());
   double mag=canvas.getMagnification();
   if(mag!=zoom){
    zoom=mag;
    // Follow zoom even while Fiji enlarges the canvas before cropping.
    Rectangle screen=usableScreen();
    int width=Math.max(260,Math.min(screen.width/2,(int)Math.round(viewport.width*mag)));
    int height=Math.max(140,Math.min(screen.height*2/3,(int)Math.round(viewport.height*mag)));
    setPreferredSize(new Dimension(width,height));
    reference.pack();
    keepOnScreen(reference,screen);
   }
   if(immediate&&isShowing())paintImmediately(0,0,getWidth(),getHeight());
   else repaint();
  }
  protected void paintComponent(Graphics g){
   super.paintComponent(g);
   if(viewport.isEmpty()||raw.getCanvas()==null||slice!=raw.getCurrentSlice())return;
   Image image=raw.getImage();
   if(image==null)return;
   double scale=Math.min(getWidth()/(double)viewport.width,getHeight()/(double)viewport.height);
   int dw=(int)Math.round(viewport.width*scale),dh=(int)Math.round(viewport.height*scale);
   if(dw<1||dh<1)return;
   int x=(getWidth()-dw)/2,y=(getHeight()-dh)/2;
   Graphics2D g2=(Graphics2D)g.create();
   try{
    g2.clipRect(x,y,dw,dh);
    g2.drawImage(image,x,y,x+dw,y+dh,viewport.x,viewport.y,
     viewport.x+viewport.width,viewport.y+viewport.height,this);
    if(referenceOutline.isSelected()&&edge!=null){
     g2.translate(x,y);
     g2.setColor(Color.ORANGE);
     g2.setStroke(new BasicStroke(1.25f));
     g2.setRenderingHint(RenderingHints.KEY_ANTIALIASING,RenderingHints.VALUE_ANTIALIAS_ON);
     g2.draw(java.awt.geom.AffineTransform.getScaleInstance(dw/(double)viewport.width,dh/(double)viewport.height).createTransformedShape(edge));
    }
   }finally{g2.dispose();}
  }
 }
 java.awt.geom.Path2D.Float targetEdges(byte[] a,int t){
  java.awt.geom.Path2D.Float path=new java.awt.geom.Path2D.Float();
  for(int p=0;p<a.length;p++)if((a[p]&255)==t){
   int x=p%w,y=p/w;
   if(x==0||a[p-1]!=a[p]){path.moveTo(x,y);path.lineTo(x,y+1);}
   if(x==w-1||a[p+1]!=a[p]){path.moveTo(x+1,y);path.lineTo(x+1,y+1);}
   if(y==0||a[p-w]!=a[p]){path.moveTo(x,y);path.lineTo(x+1,y);}
   if(y==h-1||a[p+w]!=a[p]){path.moveTo(x,y+1);path.lineTo(x+1,y+1);}
  }
  return path;
 }
 Rectangle usableScreen(){
  GraphicsConfiguration gc=win.getGraphicsConfiguration();
  Rectangle b=gc.getBounds();Insets m=Toolkit.getDefaultToolkit().getScreenInsets(gc);
  return new Rectangle(b.x+m.left,b.y+m.top,b.width-m.left-m.right,b.height-m.top-m.bottom);
 }
 void keepOnScreen(Window window,Rectangle b){
  int x=Math.max(b.x,Math.min(window.getX(),b.x+b.width-window.getWidth()));
  int y=Math.max(b.y,Math.min(window.getY(),b.y+b.height-window.getHeight()));
  if(x!=window.getX()||y!=window.getY())window.setLocation(x,y);
 }
 void openReference(){
  reference=new JFrame("Reference",win.getGraphicsConfiguration());
  view=new ReferencePanel();reference.setContentPane(view);
  reference.setDefaultCloseOperation(JFrame.HIDE_ON_CLOSE);
  reference.addWindowListener(new WindowAdapter(){
   public void windowClosing(WindowEvent e){showReference.setSelected(false);}
  });
  showReference.addActionListener(e->{
   reference.setVisible(showReference.isSelected());
   if(showReference.isSelected()){view.sync(false);reference.toFront();}
  });
  referenceOutline.addActionListener(e->view.repaint());
  reference.setLocation(win.getX()+win.getWidth()+10,win.getY());
  reference.setVisible(true);view.sync(false);
  Rectangle b=usableScreen();
  int total=win.getWidth()+reference.getWidth()+10;
  if(total<=b.width){
   int left=Math.max(b.x,Math.min(win.getX(),b.x+b.width-total));
   win.setLocation(left,win.getY());
   reference.setLocation(left+win.getWidth()+10,win.getY());
  }else if(win.getHeight()+reference.getHeight()+10<=b.height){
   int top=Math.max(b.y,Math.min(win.getY(),b.y+b.height-win.getHeight()-reference.getHeight()-10));
   win.setLocation(win.getX(),top);
   reference.setLocation(win.getX(),top+win.getHeight()+10);
  }
  keepOnScreen(reference,b);
  if(frame.getBounds().intersects(reference.getBounds())||frame.getBounds().intersects(win.getBounds())){
   frame.setLocation(win.getX(),Math.max(win.getY()+win.getHeight(),reference.getY()+reference.getHeight())+10);
   keepOnScreen(frame,b);
  }
 }
 Overlay overlay=new Overlay();
 void update(int z){updateChanged(z,null);}
 void updateChanged(int z,BitSet changed){
  if(view!=null&&view.slice==z)view.edge=null;
  for(int k=overlay.size()-1;k>=0;k--){
   Roi old=overlay.get(k);
   if(old.getPosition()!=z)continue;
   if(changed==null){overlay.remove(k);continue;}
   for(int i=changed.nextSetBit(1);i>=0;i=changed.nextSetBit(i+1)){
    if(names[i].equals(old.getName())){overlay.remove(k);break;}
   }
  }
  byte[] a=plane(z);BitSet seen=new BitSet();
  for(byte b:a)seen.set(b&255);
  if(changed!=null)seen.and(changed);
  for(int i=seen.nextSetBit(1);i>=0;i=seen.nextSetBit(i+1)){
   Roi r=outline(a,i,z);
   if(i==targetID())r.setStrokeColor(Color.ORANGE);
   else if(i==neighborID())r.setStrokeColor(Color.CYAN);
   overlay.add(r);
  }
 }
 void refresh(){
  overlay.clear();overlay.selectable(false);
  overlay.drawLabels(named.isSelected());overlay.drawNames(named.isSelected());overlay.setLabelColor(Color.WHITE);
  for(int z=1;z<=n;z++)update(z);
  raw.setOverlay(overlay);raw.setHideOverlay(!show.isSelected());raw.draw();
 }
 class Canvas extends ImageCanvas{
  BitSet stroke;byte[] start;int z,x0,y0,t,pair,r;boolean give,nav;
  Canvas(){super(raw);}
  public void paint(Graphics graphics){
   super.paint(graphics);
   if(view!=null&&EventQueue.isDispatchThread())view.sync(stroke!=null);
  }
  public void mousePressed(MouseEvent e){
   nav=mode.getSelectedIndex()==0||IJ.spaceBarDown();
   if(nav){super.mousePressed(e);return;}
   if(!SwingUtilities.isLeftMouseButton(e))return;
   if(!show.isSelected()||raw.getHideOverlay()){show.setSelected(true);raw.setHideOverlay(false);}
   z=raw.getCurrentSlice();start=plane(z).clone();stroke=new BitSet();
   x0=offScreenX(e.getX());y0=offScreenY(e.getY());
   t=targetID();pair=neighborID();r=(Integer)radius.getValue();
   boolean shrink=mode.getSelectedIndex()==3;
   if(shrink)pair=0;
   give=(shrink||mode.getSelectedIndex()==2)^e.isShiftDown();
   paintTo(x0,y0);
  }
  void paintTo(int x,int y){
   if(z!=raw.getCurrentSlice())return;
   int steps=Math.max(1,Math.max(Math.abs(x-x0),Math.abs(y-y0)));
   for(int j=0;j<=steps;j++){
    int cx=x0+Math.round((x-x0)*j/(float)steps),cy=y0+Math.round((y-y0)*j/(float)steps);
    for(int v=Math.max(0,cy-r);v<=Math.min(h-1,cy+r);v++)
     for(int u=Math.max(0,cx-r);u<=Math.min(w-1,cx+r);u++)
      if((v-cy)*(v-cy)+(u-cx)*(u-cx)<=r*r)stroke.set(v*w+u);
   }
   x0=x;y0=y;
   byte[] a=transfer(start,w,stroke,t,pair,give);
   byte[] current=plane(z);
   BitSet changed=new BitSet(256);int count=0;
   for(int i=0;i<a.length;i++){
    if(a[i]!=start[i])count++;
    if(a[i]==current[i])continue;
    changed.set(current[i]&255);changed.set(a[i]&255);current[i]=a[i];
   }
   if(count==0)status.setText(blocked());
   else status.setText("Z "+z+"   •   "+count+" pixels   •   "+(give?(pair==0?"Shrinking":"Giving"):"Growing")+" "+names[t]);
   if(changed.isEmpty())return;
   updateChanged(z,changed);
   // AWT may defer repaint events until a long drag ends. Paint Fiji's
   // double-buffered canvas now, preserving its zoom and pan transform.
   if(raw.getOverlay()!=overlay)raw.setOverlay(overlay);
   repaintOverlay();
   Graphics g=getGraphics();
   if(g!=null){
    try{paint(g);Toolkit.getDefaultToolkit().sync();}
    finally{g.dispose();}
   }
  }
  String blocked(){
   if(pair==t)return "Choose a different neighbor";
   if(give&&pair<0)return "Brush from a touching neighbor into "+names[t];
   if(give)return "Brush inside "+names[t]+" to give pixels";
   if(pair>0)return "Brush background or "+names[pair]+" to grow";
   if(pair==0)return "Only background can be painted";
   return "Already inside "+names[t];
  }
  public void mouseDragged(MouseEvent e){
   if(nav)super.mouseDragged(e);
   else if(stroke!=null)paintTo(offScreenX(e.getX()),offScreenY(e.getY()));
  }
  public void mouseReleased(MouseEvent e){
   if(nav){super.mouseReleased(e);return;}
   if(stroke==null)return;
   if(SwingUtilities.isLeftMouseButton(e))paintTo(offScreenX(e.getX()),offScreenY(e.getY()));
   stroke=null;byte[] a=plane(z);int count=0;
   for(int i=0;i<a.length;i++)if(a[i]!=start[i])count++;
   if(count>0){
    undo.push(new Change(z,start,a.clone()));redo.clear();dirty=true;
    if(undo.size()>100)undo.removeLast();
   }
   status.setText(count==0?blocked():"Z "+z+"   •   "+count+" pixels changed   •   Unsaved");
   repaintOverlay();
  }
 }
 void history(boolean back){
  Deque<Change> from=back?undo:redo,to=back?redo:undo;
  if(from.isEmpty())return;
  Change c=from.pop();to.push(c);
  for(Change q=c;q!=null;q=q.next){
   System.arraycopy(back?q.before:q.after,0,plane(q.z),0,w*h);
   update(q.z);
  }
  dirty=true;raw.setSlice(c.z);if(raw.getCanvas()!=null)raw.getCanvas().repaintOverlay();raw.draw();
  status.setText((back?"Undo":"Redo")+"   •   Z "+c.z+"   •   Unsaved");
 }
 // Only interpolate internal gaps. A single existing pixel counts as a labeled slice.
 static class Gap {
  final int lo,hi;
  Gap(int lo,int hi){this.lo=lo;this.hi=hi;}
  public String toString(){return "Z "+(lo+1)+(hi>lo+2?"–"+(hi-1):"")+"   (anchors "+lo+", "+hi+")";}
 }
 ArrayList<Gap> gaps(int t){
  ArrayList<Gap> list=new ArrayList<>();int prev=0;
  for(int z=1;z<=n;z++)for(byte value:plane(z))if((value&255)==t){
   if(prev!=0&&z>prev+1)list.add(new Gap(prev,z));
   prev=z;break;
  }
  return list;
 }
 class Anchor {
  double x,y;
  int area;
  FloatProcessor distance;
  Anchor(int z,int t){
   byte[] a=plane(z),mask=new byte[a.length];
   for(int i=0;i<a.length;i++)if((a[i]&255)==t){
    x+=i%w;y+=i/w;area++;mask[i]=(byte)255;
   }
   if(area==0)throw new IllegalArgumentException("Empty anchor");
   x/=area;y/=area;
   ij.plugin.filter.EDM edm=new ij.plugin.filter.EDM();
   ByteProcessor binary=new ByteProcessor(w,h,mask,null);
   distance=edm.makeFloatEDM(binary,0,true);
   binary.invert();
   FloatProcessor outside=edm.makeFloatEDM(binary,0,false);
   for(int i=0;i<a.length;i++)distance.setf(i,distance.getf(i)-outside.getf(i));
  }
  double sample(double u,double v){
   if(u<0||v<0||u>w-1||v>h-1)return -1;
   return distance.getInterpolatedValue(u,v);
  }
 }
 // Find a dark cut with brighter tissue just inside. The penalty and the
 // bounded search keep weak or flat fluorescence close to the shape estimate.
 void refine(FloatProcessor d,int z,double strength){
  if(strength<=0)return;
  FloatProcessor im=raw.getStack().getProcessor(z).duplicate().convertToFloatProcessor();
  im.blurGaussian(0.9);
  FloatProcessor moves=new FloatProcessor(w,h),weights=new FloatProcessor(w,h);
  double low=Double.POSITIVE_INFINITY,high=Double.NEGATIVE_INFINITY;
  for(int i=0;i<w*h;i++)if(Math.abs(d.getf(i))<4){
   float v=im.getf(i);if(Float.isFinite(v)){low=Math.min(low,v);high=Math.max(high,v);}
  }
  if(!(high>low))return;
  for(int y=1;y<h-1;y++)for(int x=1;x<w-1;x++){
   int i=x+y*w;
   if(Math.abs(d.getf(i))>1.1)continue;
   double nx=d.getf(i-1)-d.getf(i+1),ny=d.getf(i-w)-d.getf(i+w);
   double mag=Math.hypot(nx,ny);if(mag<.01)continue;
   nx/=mag;ny/=mag;
   double cx=x+nx*d.getf(i)*.55,cy=y+ny*d.getf(i)*.55;
   double best=Double.POSITIVE_INFINITY,shift=0;
   for(int k=-6;k<=6;k++){
    double s=k*.5,px=cx+nx*s,py=cy+ny*s,ix=px-2*nx,iy=py-2*ny;
    if(Math.min(px,ix)<0||Math.max(px,ix)>w-1||Math.min(py,iy)<0||Math.max(py,iy)>h-1)continue;
    double cut=im.getInterpolatedValue(px,py),inside=im.getInterpolatedValue(ix,iy);
    double cost=(cut-.65*inside)/(high-low)+.038*s*s;
    if(cost<best){best=cost;shift=s;}
   }
   moves.setf(i,(float)shift);weights.setf(i,1f);
  }
  moves.blurGaussian(1.6);weights.blurGaussian(1.6);
  for(int i=0;i<w*h;i++){
   double v=d.getf(i);
   if(Math.abs(v)<=3.5)d.setf(i,(float)(v+strength*moves.getf(i)/Math.max(.01,weights.getf(i))));
  }
 }
 Change interpolate(Gap g,int t,int pair,boolean snap){
  if(g.lo<1||g.hi>n||g.hi<=g.lo+1||t<1||t>255||t==pair)throw new IllegalArgumentException("Check the gap and target.");
  Anchor a=new Anchor(g.lo,t),b=new Anchor(g.hi,t);
  Change head=null,last=null;
  for(int z=g.lo+1;z<g.hi;z++){
   byte[] src=plane(z);
   for(byte v:src)if((v&255)==t)throw new IllegalArgumentException("A labeled slice cannot be replaced.");
   double f=(z-g.lo)/(double)(g.hi-g.lo);
   double dx=b.x-a.x,dy=b.y-a.y;
   FloatProcessor d=new FloatProcessor(w,h);
   for(int y=0;y<h;y++)for(int x=0;x<w;x++){
    double value=(1-f)*a.sample(x-f*dx,y-f*dy)+f*b.sample(x+(1-f)*dx,y+(1-f)*dy);
    d.setf(x,y,(float)value);
   }
   // For tiny or thin anchors, fall back to the unrefined shape if it collapses.
   FloatProcessor refined=(FloatProcessor)d.duplicate();
   if(snap)refine(refined,z,Math.min(1,Math.min(f,1-f)*4));
   BitSet prior=new BitSet(),proposed=new BitSet();
   for(int i=0;i<src.length;i++){
    if(d.getf(i)>0)prior.set(i);
    if(refined.getf(i)>0)proposed.set(i);
   }
   if(prior.isEmpty())throw new IllegalArgumentException("The anchor shapes have no common interior at Z "+z+". Paint an intermediate slice first.");
   if(proposed.cardinality()<.55*prior.cardinality()||proposed.cardinality()>1.6*prior.cardinality())proposed=prior;
   byte[] result=src.clone();int count=0;
   for(int p=proposed.nextSetBit(0);p>=0;p=proposed.nextSetBit(p+1)){
    int old=src[p]&255;
    if(old==0||pair<0||old==pair){result[p]=(byte)t;count++;}
   }
   if(count==0)throw new IllegalArgumentException("No editable pixels at Z "+z+". Check protected neighbors or use Automatic.");
   Change c=new Change(z,src.clone(),result);
   if(head==null)head=c;else last.next=c;
   last=c;
  }
  return head;
 }
 void applyGap(Change head){
  for(Change q=head;q!=null;q=q.next)
   if(!Arrays.equals(q.before,plane(q.z)))throw new IllegalStateException("Labels changed. Preview again.");
  redo.clear();redo.push(head);history(false);
  if(undo.size()>100)undo.removeLast();
  status.setText("Interpolated   •   Unsaved");
 }
 // Preview is rendered from copies. Nothing reaches the label stack until Apply.
 void previewGap(Gap g,Change head,int t){
  ArrayList<Change> pages=new ArrayList<>();
  int[] lost=new int[256];int x1=w,x2=0,y1=h,y2=0;
  for(Change q=head;q!=null;q=q.next){
   pages.add(q);
   for(int i=0;i<q.after.length;i++)if(q.before[i]!=q.after[i]){
    lost[q.before[i]&255]++;
    x1=Math.min(x1,i%w);x2=Math.max(x2,i%w);
    y1=Math.min(y1,i/w);y2=Math.max(y2,i/w);
   }
  }
  final int left=Math.max(0,x1-15),top=Math.max(0,y1-15);
  final int cw=Math.min(w,x2+16)-left,ch=Math.min(h,y2+16)-top;
  final double scale=Math.min(7,Math.min(520.0/cw,380.0/ch));
  JLabel image=new JLabel("",JLabel.CENTER),caption=new JLabel();
  JSlider slider=new JSlider(0,pages.size()-1,pages.size()/2);
  JCheckBox outlines=new JCheckBox("Show proposed outlines",true);
  Runnable render=()->{
   Change q=pages.get(slider.getValue());
   ImageProcessor ip=raw.getStack().getProcessor(q.z).duplicate();
   ip.setMinAndMax(raw.getDisplayRangeMin(),raw.getDisplayRangeMax());
   ByteProcessor gray=ip.convertToByteProcessor(true);
   java.awt.image.BufferedImage view=new java.awt.image.BufferedImage(cw,ch,java.awt.image.BufferedImage.TYPE_INT_RGB);
   for(int y=0;y<ch;y++)for(int x=0;x<cw;x++){
    int i=(top+y)*w+left+x,v=q.after[i]&255;
    int color=gray.get(i)*0x010101;
    if(outlines.isSelected()&&v!=0)for(int j=0;j<4;j++){
     int k=adjacent(i,j,w,w*h);
     if(k<0||q.after[k]!=q.after[i]){color=(v==t?Color.ORANGE:Color.CYAN).getRGB();break;}
    }
    view.setRGB(x,y,color);
   }
   image.setIcon(new ImageIcon(view.getScaledInstance(Math.max(1,(int)(cw*scale)),Math.max(1,(int)(ch*scale)),Image.SCALE_REPLICATE)));
   caption.setText("Z "+q.z+"   •   "+names[t]+" in orange, neighbors in cyan");
  };
  slider.addChangeListener(e->render.run());outlines.addActionListener(e->render.run());render.run();
  StringBuilder msg=new StringBuilder("Pixels reassigned across the gap");
  for(int i=0;i<lost.length;i++)if(lost[i]>0)msg.append("\n").append(i==0?"Background":names[i]).append("   ").append(lost[i]);
  JTextArea detail=new JTextArea(msg.toString(),Math.min(5,msg.toString().split("\n").length),32);
  detail.setEditable(false);
  Object[] items={g.toString(),caption,image,slider,outlines,new JScrollPane(detail)};
  int action=JOptionPane.showOptionDialog(frame,items,"Preview interpolation",JOptionPane.DEFAULT_OPTION,JOptionPane.PLAIN_MESSAGE,null,new String[]{"Apply gap","Cancel"},"Cancel");
  if(action==0)applyGap(head);
 }
 void chooseGap(){
  int t=targetID();ArrayList<Gap> list=gaps(t);
  if(list.isEmpty()){JOptionPane.showMessageDialog(frame,"No internal gaps for "+names[t]+". A missing slice must have a labeled slice on both sides.");return;}
  JComboBox<Gap> gaps=new JComboBox<>(list.toArray(new Gap[0]));
  for(Gap g:list)if(raw.getCurrentSlice()>g.lo&&raw.getCurrentSlice()<g.hi)gaps.setSelectedItem(g);
  JCheckBox snap=new JCheckBox("Refine using fluorescence",true);
  JComboBox<String> protection=new JComboBox<>();
  protection.addItem("Automatic — any neighbor");protection.addItem("Background only");
  if(neighborID()>0&&neighborID()!=t)protection.addItem("Background and "+names[neighborID()]+" only");
  protection.setSelectedIndex(neighborID()<0?0:protection.getItemCount()-1);
  Object[] fields={"Fill missing slices for "+names[t],gaps,"Allow replacement of",protection,snap};
  if(JOptionPane.showConfirmDialog(frame,fields,"Interpolate Missing Slices",JOptionPane.OK_CANCEL_OPTION,JOptionPane.PLAIN_MESSAGE)!=JOptionPane.OK_OPTION)return;
  int pair=protection.getSelectedIndex()==0?-1:protection.getSelectedIndex()==1?0:neighborID();
  Gap g=(Gap)gaps.getSelectedItem();
  try{previewGap(g,interpolate(g,t,pair,snap.isSelected()),t);}
  catch(IllegalArgumentException|IllegalStateException e){JOptionPane.showMessageDialog(frame,e.getMessage());}
 }
 Canvas makeCanvas(){return new Canvas();}
 void open(){
  raw.setTitle("Glomerulus editor   "+id);
  frame=new JFrame("Glomeruli   •   "+id);
  frame.setDefaultCloseOperation(JFrame.DO_NOTHING_ON_CLOSE);
  JPanel panel=new JPanel(new GridLayout(0,2,8,7));panel.setBorder(BorderFactory.createEmptyBorder(12,12,12,12));
  target=new JComboBox<>();other=new JComboBox<>();other.addItem("Automatic");other.addItem("0   Background");
  for(int i:ids){String s=i+"   "+names[i];target.addItem(s);other.addItem(s);}
  target.setSelectedIndex(atlas?24:0);other.setSelectedIndex(atlas?59:(ids.length>1?3:1));
  mode=new JComboBox<>(new String[]{"Navigate / zoom","Grow target","Give to neighbor","Shrink target"});
  radius=new JSpinner(new SpinnerNumberModel(3,0,35,1));
  panel.add(new JLabel("Target   (orange)"));panel.add(target);
  panel.add(new JLabel("Neighbor   (cyan)"));panel.add(other);
  panel.add(new JLabel("Brush mode"));panel.add(mode);
  panel.add(new JLabel("Radius in pixels"));panel.add(radius);
  named=new JCheckBox("Show names",false);show=new JCheckBox("Show outlines",true);panel.add(show);panel.add(named);
  showReference=new JCheckBox("Reference window",true);
  referenceOutline=new JCheckBox("Reference outline",true);
  panel.add(showReference);panel.add(referenceOutline);
  JButton u=new JButton("Undo"),r=new JButton("Redo"),save=new JButton("Save revision"),jump=new JButton("Go to target");
  panel.add(u);panel.add(r);panel.add(jump);panel.add(save);
  status=new JLabel("Choose a brush mode to edit boundaries.",JLabel.CENTER);
  JButton fillGap=new JButton("Interpolate Missing Slices");
  fillGap.addActionListener(e->chooseGap());
  JButton saveAs=new JButton("Save As…");
  saveAs.addActionListener(e->saveAsDialog());
  JPanel footer=new JPanel(new GridLayout(0,1));footer.add(fillGap);footer.add(saveAs);footer.add(status);
  frame.add(panel);frame.add(footer,BorderLayout.SOUTH);
  win=new StackWindow(raw,makeCanvas()){
   public boolean close(){
    if(dirty&&JOptionPane.showConfirmDialog(frame,"Discard unsaved glomerulus edits?","Close editor",JOptionPane.YES_NO_OPTION)!=JOptionPane.YES_OPTION)return false;
    boolean ok=super.close();if(ok){if(reference!=null)reference.dispose();frame.dispose();}return ok;
   }
  };
  frame.addWindowListener(new WindowAdapter(){public void windowClosing(WindowEvent e){win.close();}});
  frame.setAlwaysOnTop(true);frame.pack();frame.setLocationByPlatform(true);frame.setVisible(true);
  target.addActionListener(e->refresh());other.addActionListener(e->refresh());
  named.addActionListener(e->refresh());show.addActionListener(e->raw.setHideOverlay(!show.isSelected()));
  mode.addActionListener(e->{
   raw.deleteRoi();
   if(mode.getSelectedIndex()>0){show.setSelected(true);raw.setHideOverlay(false);}
   String[] tips={"Choose a brush mode to edit boundaries.","Paint outward to expand the target","Paint the target to transfer pixels","Paint inside the target to erase to background"};
   status.setText(tips[mode.getSelectedIndex()]);
  });
  jump.addActionListener(e->jump());u.addActionListener(e->history(true));r.addActionListener(e->history(false));
  save.addActionListener(e->{try{markSaved(saveRevision());}
   catch(Exception ex){IJ.handleException(ex);}});
  refresh();jump();openReference();
 }
 void jump(){
  int max=0,best=1;
  for(int z=1;z<=n;z++){int count=0;for(byte b:plane(z))if((b&255)==targetID())count++;if(count>max){best=z;max=count;}}
  if(max>0)raw.setSlice(best);else status.setText("Target absent from stack");
 }
 Path defaultBase(){
  return dir.getFileName()!=null&&dir.getFileName().toString().matches("manual_[0-9]+")?dir.getParent():dir;
 }
 Path nextRevision(Path base){
  for(int j=1;;j++){
   Path dest=base.resolve(String.format(Locale.ROOT,"manual_%03d",j));
   if(!Files.exists(dest,LinkOption.NOFOLLOW_LINKS))return dest;
  }
 }
 static String checkedName(String value,String field){
  String s=value.strip();
  if(s.isEmpty()||s.endsWith(".")||s.matches("(?i)(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])([.].*)?"))
   throw new IllegalArgumentException("Enter a valid "+field+".");
  for(char c:s.toCharArray())if(Character.isISOControl(c)||"/\\:*?\"<>|".indexOf(c)>=0)
   throw new IllegalArgumentException("Use a single "+field+" without path separators or reserved characters.");
  return s;
 }
 void markSaved(Path saved){
  dirty=false;
  String text=saved.getFileName().toString();
  status.setText("Saved   •   "+(text.length()>31?text.substring(0,28)+"…":text));
  status.setToolTipText(saved.toString());
  IJ.log("Saved corrected glomeruli in "+saved);
 }
 void saveAsDialog(){
  Path base=defaultBase();
  JTextField folder=new JTextField(base.toString(),32);
  JTextField revision=new JTextField(nextRevision(base).getFileName().toString(),28);
  JTextField key=new JTextField(id,28);
  JButton browse=new JButton("Browse…");
  browse.addActionListener(e->{
   JFileChooser fc=new JFileChooser(folder.getText());
   fc.setFileSelectionMode(JFileChooser.DIRECTORIES_ONLY);
   if(fc.showOpenDialog(folder)==JFileChooser.APPROVE_OPTION)folder.setText(fc.getSelectedFile().getAbsolutePath());
  });
  JPanel location=new JPanel(new BorderLayout(6,0));location.add(folder);location.add(browse,BorderLayout.EAST);
  JTextArea preview=new JTextArea(4,38);preview.setEditable(false);
  Runnable showNames=()->{
   String k=key.getText().strip();
   preview.setText(revision.getText().strip()+"/\n    labels_"+k+".tif\n    surfaces_"+k+".zip\n    centroids_"+k+".csv");
   preview.setCaretPosition(0);
  };
  javax.swing.event.DocumentListener listener=new javax.swing.event.DocumentListener(){
   public void insertUpdate(javax.swing.event.DocumentEvent e){showNames.run();}
   public void removeUpdate(javax.swing.event.DocumentEvent e){showNames.run();}
   public void changedUpdate(javax.swing.event.DocumentEvent e){showNames.run();}
  };
  revision.getDocument().addDocumentListener(listener);key.getDocument().addDocumentListener(listener);showNames.run();
  Object[] fields={"Output directory",location,"New revision folder",revision,"Filename identifier (without extension)",key,new JScrollPane(preview)};
  while(JOptionPane.showOptionDialog(frame,fields,"Save As",JOptionPane.OK_CANCEL_OPTION,JOptionPane.PLAIN_MESSAGE,null,new String[]{"Save","Cancel"},"Save")==0){
   try{
    if(folder.getText().isBlank())throw new IllegalArgumentException("Choose an output directory.");
    Path selected=Paths.get(folder.getText());
    if(!selected.isAbsolute())throw new IllegalArgumentException("Choose an absolute output directory.");
    markSaved(saveTo(selected,revision.getText(),key.getText()));return;
   }catch(Exception ex){
    JOptionPane.showMessageDialog(frame,ex.getMessage(),"Could not save revision",JOptionPane.ERROR_MESSAGE);
   }
  }
 }
 Path saveRevision() throws Exception{return saveTo(defaultBase(),null,id);}
 Path saveTo(Path base,String revision,String identifier)throws Exception{
  if(!Files.isDirectory(base)||!Files.isWritable(base))throw new IOException("Choose an existing writable output directory.");
  String key=revision==null?id:checkedName(identifier,"filename identifier");
  Path dest=revision==null?nextRevision(base):base.resolve(checkedName(revision,"revision folder name"));
  if(Files.exists(dest,LinkOption.NOFOLLOW_LINKS))throw new IOException("This revision already exists. Choose a different name.\n"+dest);
  Path staging=Files.createTempDirectory(base,".editing_");
  try{
   writeFiles(staging,key);
   return Files.move(staging,dest);
  }finally{
   if(Files.isDirectory(staging,LinkOption.NOFOLLOW_LINKS)){
    try(DirectoryStream<Path> files=Files.newDirectoryStream(staging)){
     for(Path p:files)Files.deleteIfExists(p);
    }
    Files.deleteIfExists(staging);
   }
  }
 }
 void writeFiles(Path staging,String identifier)throws Exception{
  String filename="labels_"+identifier+".tif";
  if(!new FileSaver(labels).saveAsTiffStack(staging.resolve(filename).toString()))throw new IOException("TIFF write failed");
  ImagePlus test=IJ.openImage(staging.resolve(filename).toString());
  if(test==null||test.getStackSize()!=n)throw new IOException("Invalid TIFF");
  long[][] sum=new long[256][4];
  try(ZipOutputStream zip=new ZipOutputStream(Files.newOutputStream(staging.resolve("surfaces_"+identifier+".zip")))){
   for(int z=1;z<=n;z++){
    byte[] a=plane(z);
    if(!Arrays.equals(a,(byte[])test.getStack().getPixels(z)))throw new IOException("TIFF mismatch");
    BitSet seen=new BitSet();
    for(int p=0;p<a.length;p++){
     int i=a[p]&255;if(i==0)continue;
     seen.set(i);sum[i][0]+=p%w;sum[i][1]+=p/w;sum[i][2]+=z-1;sum[i][3]++;
    }
    byte[] check=new byte[a.length];
    for(int i=seen.nextSetBit(1);i>=0;i=seen.nextSetBit(i+1)){
     Roi roi=outline(a,i,z);String key=String.format(Locale.ROOT,"%s_Z%03d.roi",names[i],z);
     byte[] blob=RoiEncoder.saveAsByteArray(roi);Roi read=new RoiDecoder(blob,key).getRoi();
     if(read.getPosition()!=z||!names[i].equals(read.getName()))throw new IOException(key);
     ByteProcessor bp=new ByteProcessor(w,h);bp.setValue(255);bp.fill(read);
     byte[] b=(byte[])bp.getPixels();
     for(int p=0;p<a.length;p++)if(b[p]!=0){
      if(check[p]!=0||(a[p]&255)!=i)throw new IOException("Overlap or mismatch in "+key);
      check[p]=(byte)i;
     }
     zip.putNextEntry(new ZipEntry(key));zip.write(blob);zip.closeEntry();
    }
    if(!Arrays.equals(a,check))throw new IOException("Missing ROI pixels on Z "+z);
   }
  }
  try(BufferedWriter out=Files.newBufferedWriter(staging.resolve("centroids_"+identifier+".csv"))){
   out.write("id,name,x,y,z,Fiji_slice,voxel_count\n");
   for(int i:ids){
    long[] s=sum[i];double count=s[3];
    out.write(i+","+names[i]+",");
    if(count>0)out.write((s[0]/count)+","+(s[1]/count)+","+(s[2]/count)+","+(1+Math.round(s[2]/count))+","+s[3]+"\n");
    else out.write(",,,,0\n");
   }
  }
 }
}
