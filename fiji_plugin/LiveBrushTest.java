import ij.*;
import java.awt.*;
import java.awt.event.*;
import java.awt.image.BufferedImage;
import java.util.Arrays;
/** Requires a graphical desktop. Exercise real ImageCanvas painting between mouse events. */
public class LiveBrushTest extends Glomerulus_Editor {
 BufferedImage display;
 int paints;
 class Probe extends Canvas {
  public void paint(Graphics screen){
   if(getWidth()<1||getHeight()<1){super.paint(screen);return;}
   display=new BufferedImage(getWidth(),getHeight(),BufferedImage.TYPE_INT_RGB);
   Graphics g=display.createGraphics();
   try{super.paint(g);}finally{g.dispose();}
   screen.drawImage(display,0,0,null);paints++;
  }
  void event(int type,int x,int y){
   int button=type==MouseEvent.MOUSE_DRAGGED?0:1;
   dispatchEvent(new MouseEvent(this,type,System.currentTimeMillis(),type==MouseEvent.MOUSE_RELEASED?0:MouseEvent.BUTTON1_DOWN_MASK,screenX(x),screenY(y),1,false,button));
  }
 }
 Canvas makeCanvas(){return new Probe();}
 void check(){
  int width=240;
  ImagePlus mask=IJ.createImage("test","8-bit black",width,160,3);
  for(int z=1;z<=3;z++){
   byte[] p=(byte[])mask.getStack().getPixels(z);
   for(int y=35;y<120;y++){
    Arrays.fill(p,y*width+30,y*width+80,(byte)25);
    Arrays.fill(p,y*width+105,y*width+143,(byte)58);
    Arrays.fill(p,y*width+143,y*width+180,(byte)60);
   }
  }
  id="live test";init(IJ.createImage("test","16-bit black",width,160,3),mask);open();
  Probe c=(Probe)win.getCanvas();
  mode.setSelectedIndex(1);int z=raw.getCurrentSlice();
  byte[] a=plane(z),original=a.clone();
  int row=70*width;
  c.event(MouseEvent.MOUSE_PRESSED,78,70);
  int last=paints;
  c.event(MouseEvent.MOUSE_DRAGGED,92,70);
  assert paints>last&&a[row+92]==25&&c.stroke!=null;
  int x=c.screenX(95),y=c.screenY(70);
  assert (display.getRGB(x,y)&0xffffff)!=0||(display.getRGB(x+1,y)&0xffffff)!=0:"no visible growth";
  last=paints;c.event(MouseEvent.MOUSE_DRAGGED,120,70);
  assert paints>last&&a[row+120]==25&&c.stroke!=null;
  assert (display.getRGB(x,y)&0xffffff)==0:"old edge still visible";
  for(ij.gui.Roi roi:overlay.toArray())if(roi.getPosition()==z){
   if(roi.getName().equals("ID_25"))assert roi.contains(120,70);
   if(roi.getName().equals("ID_58"))assert !roi.contains(120,70);
  }
  c.event(MouseEvent.MOUSE_DRAGGED,155,70);assert a[row+155]==60;
  c.event(MouseEvent.MOUSE_RELEASED,155,70);
  history(true);assert Arrays.equals(original,a);history(false);
  mode.setSelectedIndex(3);last=paints;
  c.event(MouseEvent.MOUSE_PRESSED,140,70);
  c.event(MouseEvent.MOUSE_DRAGGED,110,70);
  assert paints>last&&a[row+110]==0&&a[row+143]==60&&c.stroke!=null;
  c.event(MouseEvent.MOUSE_RELEASED,110,70);
  history(true);assert a[row+110]==25;
  mode.setSelectedIndex(2);
  c.event(MouseEvent.MOUSE_PRESSED,140,70);
  c.event(MouseEvent.MOUSE_DRAGGED,110,70);assert a[row+110]==58;
  c.event(MouseEvent.MOUSE_RELEASED,110,70);
  System.out.println("Live canvas, expansion, shrinkage, neighbor protection, transfers and history passed.");
  dirty=false;win.close();
 }
 public static void main(String[] args){
  try{EventQueue.invokeAndWait(()->new LiveBrushTest().check());}
  catch(Throwable e){e.printStackTrace();System.exit(1);}
  System.exit(0);
 }
}
