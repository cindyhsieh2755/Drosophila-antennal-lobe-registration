import ij.*;
import java.awt.*;
import java.awt.event.*;
import java.awt.image.BufferedImage;
import java.util.Arrays;
/** Desktop test. The images exist only in memory. */
public class ReferenceTest extends Glomerulus_Editor {
 BufferedImage referenceImage(){
  BufferedImage out=new BufferedImage(view.getWidth(),view.getHeight(),BufferedImage.TYPE_INT_RGB);
  Graphics g=out.createGraphics();
  try{view.paint(g);}finally{g.dispose();}
  return out;
 }
 void repaintEditor(){
  Canvas c=(Canvas)win.getCanvas();
  Graphics g=c.getGraphics();
  try{c.paint(g);}finally{g.dispose();}
 }
 boolean colored(BufferedImage image,int x,int y){
  Color c=new Color(image.getRGB(x,y));
  return c.getRed()!=c.getBlue()||c.getGreen()!=c.getBlue();
 }
 void check(){
  int width=400,height=180;
  ImagePlus mask=IJ.createImage("test","8-bit black",width,height,3);
  ImagePlus fluorescence=IJ.createImage("test fluorescence","8-bit black",width,height,3);
  for(int z=1;z<=3;z++){
   byte[] p=(byte[])mask.getStack().getPixels(z);
   Arrays.fill((byte[])fluorescence.getStack().getPixels(z),(byte)(40*z));
   for(int y=35;y<120;y++){
    if(z<3)Arrays.fill(p,y*width+30,y*width+80,(byte)25);
    Arrays.fill(p,y*width+105,y*width+143,(byte)58);
   }
  }
  id="reference test";init(fluorescence,mask);open();
  Canvas c=(Canvas)win.getCanvas();
  repaintEditor();
  assert reference.isShowing()&&view.slice==1&&view.selected==25;
  assert view.viewport.equals(c.getSrcRect());
  BufferedImage first=referenceImage();
  assert colored(first,80,70)&&!colored(first,105,70):"neighbor edge leaked";
  mode.setSelectedIndex(1);
  c.dispatchEvent(new MouseEvent(c,MouseEvent.MOUSE_PRESSED,0,MouseEvent.BUTTON1_DOWN_MASK,78,70,1,false,1));
  c.dispatchEvent(new MouseEvent(c,MouseEvent.MOUSE_DRAGGED,0,MouseEvent.BUTTON1_DOWN_MASK,92,70,1,false,0));
  BufferedImage during=referenceImage();
  assert c.stroke!=null&&!colored(during,80,70)&&colored(during,96,70):"live edit";
  c.dispatchEvent(new MouseEvent(c,MouseEvent.MOUSE_RELEASED,0,0,92,70,1,false,1));
  history(true);repaintEditor();assert colored(referenceImage(),80,70);
  history(false);repaintEditor();assert colored(referenceImage(),96,70);
  target.setSelectedIndex(1);repaintEditor();
  assert !colored(referenceImage(),96,70)&&colored(referenceImage(),105,70);
  referenceOutline.doClick();assert !colored(referenceImage(),105,70);
  referenceOutline.doClick();target.setSelectedIndex(0);
  raw.setSlice(3);repaintEditor();
  assert view.slice==3&&view.edge.getCurrentPoint()==null;
  assert (referenceImage().getRGB(10,10)&255)==120:"wrong fluorescence slice";
  raw.setSlice(2);c.setSourceRect(new Rectangle(20,25,200,90));repaintEditor();
  assert view.viewport.equals(c.getSrcRect())&&view.zoom==c.getMagnification();
  c.setSourceRect(new Rectangle(70,55,200,90));repaintEditor();
  assert view.viewport.x==70&&view.viewport.y==55;
  showReference.doClick();assert !reference.isShowing();
  raw.setSlice(1);showReference.doClick();assert reference.isShowing()&&view.slice==1;
  dirty=false;win.close();assert !reference.isDisplayable();
  System.out.println("Single outline, live brush, undo/redo, target, Z, absence, zoom, pan and window controls passed.");
 }
 public static void main(String[] args){
  try{EventQueue.invokeAndWait(()->new ReferenceTest().check());}
  catch(Throwable e){e.printStackTrace();System.exit(1);}
  System.exit(0);
 }
}
